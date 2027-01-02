"""Predict local count sequences from two other readings, with no donor labels."""

from bisect import bisect_left
from collections import Counter
from pathlib import Path
from runpy import run_path

phase = run_path(str(Path(__file__).resolve().with_name("return_phase.py")))
delta, shift = phase["delta"], phase["turn"]
records = phase["LAB"]["records"]
# Each triple is clock payer, observer, counted payer.
L, R = (0, 5, 8), (0, 11, 14)
U, V, W = (1, 2, 7), (0, 5, 16), (1, 4, 17)
inputs, targets = (L, R), (U, V, W)
zero = (0,) * 7


def count(g, site, n):
    clock, v, payer = site
    # A reading with m previous issues begins immediately after issue m.
    edges = g.got[v][clock][7 * n : 7 * n + 8]
    marks = [bisect_left(g.ticks[v], x) for x in edges]
    assert len(marks) == 8 and marks[0] > 0
    assert all(a < b for a, b in zip(marks, marks[1:]))
    pos = [bisect_left(g.got[v][payer], g.ticks[v][m - 1]) for m in marks]
    return tuple(b - a for a, b in zip(pos, pos[1:]))


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def seven(x):
    return tuple(7 * j for j in x)


def split(left, right):
    """Return seven times each forecast, even when the result is nonintegral."""
    assert sum(left) == sum(right) == 0
    rhs = delta(shift(left, 2), shift(right, -1))
    chain = [0]
    for d in rhs:
        chain.append(chain[-1] + d)
    assert chain.pop() == 0
    v = tuple(7 * x - sum(chain) for x in chain)
    u = delta(seven(shift(right, -1)), v)
    assert sum(u) == sum(v) == 0
    assert plus(shift(u, -2), shift(v, -3)) == seven(left)
    assert shift(plus(u, v), 1) == seven(right)
    residue = sum(j * d for j, d in enumerate(delta(left, right))) % 7
    assert all(t % 7 == residue for t in v)
    assert all(t % 7 == (-residue) % 7 for t in u)
    return residue, (u, v, plus(v, shift(v, 3)))


def pilot():
    blank = {}
    pilot_words = {}
    for name, flip, job, g, _ in records():
        if name != "start" or flip:
            break
        a, b, k, one = job
        if k or one != 300 or (a, b) not in [(0, 0), (12, 0), (0, 12)]:
            continue
        obs = {s: count(g, s, 15) for s in inputs + targets}
        if not (a or b):
            blank = obs
        else:
            pilot_words[bool(a)] = [delta(obs[s], blank[s]) for s in inputs + targets]
    la, ra, ua, va, wa = pilot_words[True]
    lb, rb, ub, vb, wb = pilot_words[False]
    assert va == wa == ub == zero
    assert la == shift(ua, -2) and ra == shift(ua, 1)
    assert lb == shift(vb, -3) and rb == shift(vb, 1) and wb == plus(vb, shift(vb, 3))
    assert vb == tuple(-ua[-j] for j in range(7))
    assert ua == (0, 0, 0, 0, 0, 1, -1) and vb == (0, 1, -1, 0, 0, 0, 0)
    return blank, ua, vb


def check():
    blank, ua, vb = pilot()
    outcomes, alarms, settings = Counter(), Counter(), Counter()
    for name, flip, job, g, _ in records():
        n = 15 + job[2]
        left, right = [delta(count(g, s, n), blank[s]) for s in inputs]
        residue, pred = split(left, right)
        # Use the preparation label only in the audit, after both forecasts.
        grants = job[1] if name == "records" else 2
        alarms[grants, residue] += 1
        for _, src, _ in inputs:
            end = g.got[src][0][7 * n + 7]
            reach = g.front(src, end, True)
            for clock, v, _ in targets:
                opening = g.got[v][clock][7 * (n + 3)]
                issue = bisect_left(g.ticks[v], opening)
                assert issue and reach[v] < g.ticks[v][issue - 1] < opening
        blocks = []
        for k in range(5):
            row = tuple(delta(count(g, s, n + k), blank[s]) for s in targets)
            blocks.append(row)
            ok = tuple(seven(x) == p for x, p in zip(row, pred, strict=True))
            outcomes[grants, k, ok] += 1
        if residue:
            continue
        u, v, w = blocks[3]
        assert u in (zero, ua) and v in (zero, vb)

        # Reflection of both inputs interchanges the two directions.
        def rev(x, j):
            return tuple(-x[(j - t) % 7] for t in range(7))

        _, (a, b, _) = split(rev(left, 2), rev(right, 2))
        assert (a, b) == (seven(rev(v, 0)), seven(rev(u, 0)))
        settings[any(u), any(v)] += 1
        assert plus(blank[U], u) == shift(blank[U], -2 * any(u))
        for site, x, y in zip(targets, blocks[2], blocks[3], strict=True):
            # Also test raw counts with only a constant mean removed.
            raw = plus(x, blank[site]) + plus(y, blank[site])
            assert sum(raw[:7]) == sum(raw[7:]) == 4
            c = [7 * sum(raw[i] * raw[i + k] for i in range(7)) - 16 for k in range(3)]
            assert c == ([12, -2, -9] if site != U and any(v) else [12, -9, 5])
            assert c[0] * c[2] - c[1] ** 2 < 0
        # Use the next actual block for lagged products beyond the boundary.
        for x, y in zip(blocks[2][:2], blocks[3][:2], strict=True):
            if any(x):
                corr = [sum(x[i] * (x + y)[i + k] for i in range(7)) for k in range(8)]
                assert corr == [2, -1, 0, 0, 0, 0, -1, 2]
                assert corr[0] * corr[2] - corr[1] ** 2 == -1
        for k in (2, 3):
            assert blocks[k] == (u, v, plus(v, shift(v, 3)))
    assert alarms == {(2, 0): 532, (1, 1): 48, (0, 2): 48}
    assert settings == {
        (False, False): 18,
        (True, False): 110,
        (False, True): 110,
        (True, True): 294,
    }
    yes = (True,) * 3
    no = (False,) * 3
    assert outcomes == {
        **{(2, k, yes): a for k, a in enumerate((496, 528, 532, 532, 492))},
        (2, 0, (False, True, True)): 16,
        (2, 0, (True, True, False)): 16,
        (2, 0, (False, True, False)): 4,
        (2, 1, (True, True, False)): 4,
        (2, 4, (True, False, True)): 40,
        **{(i, k, no): 48 for i in (0, 1) for k in range(5)},
    }
    print("Grants at 32 and residue", alarms)
    print("Three later words agree by block", [outcomes[2, k, yes] for k in range(5)])
    print("Both channels present", settings[True, True])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
