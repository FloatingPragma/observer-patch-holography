"""Compare two delivered pairs to predict both endpoints. See SIX_CUTS.md."""

from fractions import Fraction as F
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "seven.py"))
D = S["D"]
C = S["C"]
READ = S["S"]["T"]["READ"]
DIGEST = "ebb8238180a38595cb8d25f8336b79d768f2b5d5e2d48eddb355c1030563d649"


def turns():
    # For every grant basis vector solve for the number of turns.
    a = [
        [F(3 * (u == v) - D[v].count(u)) for v in D] + [F(u == v) for v in D] for u in D
    ]
    for i, row in enumerate(a):
        pivot = row[i]
        row[:] = [x / pivot for x in row]
        for other in a:
            if other is not row:
                other[:] = [x - other[i] * y for x, y in zip(other, row, strict=True)]
    assert all(row[:8] == [F(i == j) for j in range(8)] for i, row in enumerate(a))
    inv = {u: row[8:] for u, row in zip(D, a, strict=True)}
    assert lcm(*(x.denominator for row in inv.values() for x in row)) == 1040
    for u in D:
        for i, v in enumerate(D):
            assert inv[u][i] > 0
            assert 3 * inv[u][i] - sum(inv[w][i] for w in D if u in D[w]) == (u == v)
    exits = {u: D[u][k - 1] for u, k in zip(D, C["HAND"], strict=True)}
    for u in D:
        for _ in D:
            if not u:
                break
            u = exits[u]
        assert not u
    for path in ((19, 8, 3), (40, 23, 10, 3)):
        assert all(v in D[u] for u, v in zip(path, path[1:]))
    for f in ((0, 0), (0, 1), (1, 0), (1, 1)):
        for side in (0, 1):
            assert f[f[f[side]]] == f[side]

    assert max(inv[3]) == F(483, 1040)
    return 3 * 483


def forecast(pair4, pair6):
    result = []
    for x, y in zip(pair4, pair6, strict=True):
        n, rem = divmod(y - x, 2)
        assert n > 0 and not rem
        result.append(n)
    return tuple(result)


def verify(row, rev):
    grant, start, *laps = row
    assert len(laps) == 6 and start == [121, 122]
    answer = forecast(laps[3][2], laps[5][2])
    opening = (start, [[0, 0]] * 8, C["HAND"], 1, [i % 2 for i in D])
    for i, (words, marks, pair, prefix) in enumerate(laps):
        r = S["W"]["Replay"](opening, rev, 3, 0, 10, 0)
        r.stock.update(dict(zip(S["SITES"], grant, strict=True)))
        r.finish()
        assert tuple(r.hand.values()) == C["HAND"]
        assert r.report()[0] == words and tuple(map(len, marks)) == answer
        assert r.local() == S["W"]["F"]["clip"](marks, opening[0])
        assert pair == r.known[3]
        if i:
            assert not prefix and marks == r.raw
        opening = S["next_opening"](r)
    return answer


def blind_ratio(samples, bound):
    # No purchase labels, remote books, grant vector or side transitions.
    assert len(samples) == 8 * bound + 1
    tail = samples[4 * bound :]
    diffs = [(c - a, d - b) for (a, b), (c, d) in zip(tail, tail[1:])]
    # Prefix function: shortest period is length minus longest proper border.
    border = [0] * len(diffs)
    for i in range(1, len(diffs)):
        j = border[i - 1]
        while j and diffs[i] != diffs[j]:
            j = border[j - 1]
        border[i] = j + (diffs[i] == diffs[j])
    period = len(diffs) - border[-1]
    assert 0 < period <= 2 * bound and diffs[period:] == diffs[:-period]
    return F(tail[period][0] - tail[0][0], tail[period][1] - tail[0][1])


def unmarked_cuts(row, rev, bound):
    grants, start, *laps = row
    stream = []
    opening = (start, [[0, 0]] * 8, C["HAND"], 1, [i % 2 for i in D])
    j = 0
    while len(stream) < 8 * bound + 1 + 37:
        r = S["W"]["Replay"](opening, rev, 3, 0, 10, 0)
        r.stock.update(dict(zip(S["SITES"], grants, strict=True)))
        while any(r.stock.values()):
            n = len(r.words[3])
            r.step()
            if len(r.words[3]) > n and r.words[3][-1] < 3:
                stream.extend([tuple(r.known[3])] * (len(r.words[3]) - n))
        # Replay the six native purchases, then test the proved periodic extension.
        w = r.report()[0]
        if j < 6:
            assert w == laps[j][0] and r.known[3] == laps[j][2]
        else:
            assert w == laps[1 + (j - 1) % 2][0]
        assert tuple(r.hand.values()) == C["HAND"]
        opening = S["next_opening"](r)
        j += 1
    estimates = [blind_ratio(stream[i : i + 8 * bound + 1], bound) for i in (0, 37)]
    assert estimates[0] == estimates[1]
    return estimates[0]


def check():
    bound = turns()
    panels = READ(HERE / "six_cuts.json.gz", DIGEST)
    old = READ(HERE / "seven.json.gz", S["DIGEST"])
    wide = READ(HERE / "wide.json.gz", S["S"]["DIGEST"])
    assert len(panels) == 2 and {key[0] for key, *_ in panels} == {False, True}
    for (key, *rows), (a, *prior), (b, *other) in zip(panels, old, wide, strict=True):
        assert key == a == b and len(rows) == 13
        forecasts = [verify(row, key[0]) for row in rows]
        for row, (ell, right) in zip(rows, forecasts, strict=True):
            assert unmarked_cuts(row, key[0], bound) == F(ell, right)
        assert (
            len({tuple(S["event"](lap[0], 3) for lap in row[2:5]) for row in rows[:7]})
            == 1
        )
        for row, (archive, _) in zip(rows[:7], prior, strict=True):
            assert (
                row[:2] == archive[:2] and [lap[:2] for lap in row[2:]] == archive[2:8]
            )
        for row, archive in zip(rows[8:], other, strict=True):
            assert row[0] == [0, 0, archive[0][1], 0, 0, archive[0][3]]
            assert row[1] == archive[1] and [lap[:2] for lap in row[2:]] == archive[2:8]
        assert rows[7][0] == [520, 381, 96, 6, 3, 34]
        assert forecasts[0] == (198, 150) and forecasts[7] == (198, 153)
        first, extra = rows[0][2], rows[7][2]
        assert first[3][:19] == extra[3][:19]
        assert first[3][13] == [28, 70, 132, 135]
        assert first[3][19] == [40, 100, 138, 138] and extra[3][19] == [
            40,
            100,
            138,
            141,
        ]
        assert S["event"](first[0], 3)[:100] == S["event"](extra[0], 3)[:100]
        print("Reversed priority", key[0], "both counts recovered", forecasts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
