"""Causal selection on F's payments and a delayed check on the same book."""

from collections import Counter, defaultdict
from itertools import islice, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RULE = Path("openRSI/measurement/clock/reciprocity.py")
LAW = next(p for p in HERE.parents if (p / RULE).is_file())
R = run_path(str(LAW / RULE))
SRC, SHARP, TURN = R["SRC"], R["SHARP"], R["TURN"]


def payments(word, y):
    """Close an outgoing block on the first intake of the next group."""
    block = set()
    for op in word:
        if op < 3:
            block.add(op)
        elif block:
            yield (y + 2) % 3 in block, (y + 1) % 3 in block
            block.clear()


def dates(pairs):
    """Yield last complete group, source index, split and prior U without lookahead."""
    u, v = [None], [None]
    for t, (a, b) in enumerate(islice(pairs, 104), 1):
        u.append(a)
        v.append(b)
        if t == 16:
            left, right = [
                next(j for j in range(13, 17) if not bits[j]) for bits in (u, v)
            ]
            lag = 3 - ((right - left) % 4)
            assert lag in (1, 2)
        if t >= 38 and (j := t - lag) >= 37:
            code = sum((u[j - d] == v[t - d]) << k for k, d in enumerate((0, 2, 1)))
            yield t, j, code, u[t - 1]


def keep(stream, i, guard=True):
    """Commit on receipt. No query, grant label, list length or future pages."""
    balance = 0
    last = 0
    checked = False
    for t, j, v, prior in stream:
        agree = R["sign"]((i ^ 3) & v) == 1
        if j <= 58:
            if (j - 37) % 3 or (j >= 49 and not agree):
                continue
        else:
            if v != 7 or j - last < 3:
                continue
            if not checked:
                checked = True
                if guard and not prior:
                    continue
        last = j
        balance += 1 if agree else -1
        yield t, j, v
        if j > 58 and balance == 0:
            return


def project(y, d, q, z, a, b, pulse):
    """F,Y projection while P,D each pay once per group. Stocks above one."""
    h = k = 0
    f, leaf = q, 3 * z
    out = []
    for t in range(1, 105):
        n = min(3, leaf)
        f += 2 + ((d - k) % 3 < n)
        k = (k + n) % 3
        leaf -= n
        m = min(3, f)
        leaf += (y - h) % 3 < m
        out.append(((y + 2 - h) % 3 < m, (y + 1 - h) % 3 < m))
        h = (h + m) % 3
        f -= m
        if t == 22:
            f += a
            leaf += b
        f += t == pulse
    return tuple(out)


def source_words():
    """Match F with the two separate payee books. Neither sees the other's door."""
    for label, digest in SRC["DIGESTS"].items():
        for lab in SRC["archive"](SRC["HERE"] / (label + ".json.gz"), digest):
            p, _, d, _, _, f, y = sites = lab["sites"]
            chart = {int(k): v for k, v in lab["chart"].items()}
            fy = chart[f][0].index(y)
            yd = chart[y][0].index(f)
            assert sorted(chart[y][0]) == [-1, -1, f]
            for key, run in lab["runs"].items():
                words = run["words"]
                word = bytes.fromhex(words[str(f)])
                pairs = tuple(islice(payments(word, fy), 104))
                _, paid = SRC["ORBIT"]["read_f"](word, chart[f], p, d, y)
                assert paid == SRC["ORBIT"]["payees"](words, chart, sites)
                first = chart[f][0][(fy + 2) % 3]
                assert pairs == tuple((a, b) if first == p else (b, a) for a, b in paid)
                r = SRC["M"]["read"](word, chart[f][0], y)[0]
                mode = key[2:] if label == "books" else "four"
                plan = SRC["M"]["grants"](f, y, r, mode)
                pulse = next((t for t in plan if 22 < t < 104), None)
                a, b, _ = SRC["M"]["SETTINGS"][mode]
                assert pairs == project(fy, yd, int(key[1]), int(key[0]), a, b, pulse)
                yield f, key, pairs, pulse


def opportunity(pages):
    """Score a forecast made on the first 7 after the moving block."""
    k = next(n for n, (_, j, v, _) in enumerate(pages) if j > 58 and v == 7)
    t, j, _, bit = pages[k]
    forecast = (7, 7, 7, 7, 7, 7) if bit else (7, 6, 2, 1, 5, 7)
    assert tuple(v for _, _, v, _ in pages[k : k + 6]) == forecast
    assert all(v == 7 for _, _, v, _ in pages[k + (0 if bit else 5) :])
    return t, j, bit


def compare(effects, i, data):
    """Check the admitted path against all measured copy responses."""

    def score(k, name):
        return sum(effects[f"S{i}"][v[0]] == effects[name][v[k]] for v in data)

    state = i
    for k in range(len(data[0])):
        weights = R["endpoint"]([1, 2, 5, 6, 7, 7], state, effects)
        assert Counter(v[k] for v in data for _ in range(2)) == weights
        for name in effects:
            assert score(k, name) == 8 * R["reading"](weights, state, name, effects)
        state = R["CYCLE"][state]
    if i == 1:
        assert [[score(k, f"S{j}") for k in range(5)] for j in (0, 1, 4)] == [
            [2] * 5,
            [8, 5, 2, 5, 8],
            [5, 8, 5, 2, 5],
        ]


def check():
    panels = list(R["observed"]())
    assert panels[0] == panels[1] == panels[2]
    effects = panels[0]
    R["detector"]([1, 2, 5, 6, 7, 7], effects)
    histories = set()
    views = defaultdict(dict)
    counts = Counter()
    final = Counter()
    for f, key, pairs, pulse in source_words():
        pages = list(dates(pairs))
        codes = {j: v for _, j, v, _ in pages}
        if pulse is None:
            assert 7 not in codes.values()
            assert all(len(list(keep(dates(pairs), i))) < 8 for i in SHARP)
            counts["no grant"] += 1
            continue
        t, j, bit = opportunity(pages)
        counts["steady" if bit else "transient"] += 1
        aligned = tuple(
            (v, pairs[n - 1][0], pairs[m - 1][1]) for m, n, v, _ in pages if n <= j
        )
        view = (f, t - j, j, aligned)
        views[view].setdefault(bit, key)
        for i in SHARP:
            limit = 4
            sample = list(keep(dates(pairs), i))
            early = list(keep(dates(pairs), i, False))
            assert len(sample) == len(early) == 8
            assert all(b[1] - a[1] >= 3 for a, b in zip(sample, sample[1:]))
            assert [v for _, _, v in sample] == [v for _, _, v in early]
            data = tuple(
                tuple(codes[n + k] for k in range(limit + 1)) for _, n, _ in sample
            )
            assert all(TURN[a] == b for seq in data for a, b in zip(seq, seq[1:]))
            if (i, data) not in histories:
                compare(effects, i, data)
                histories.add((i, data))
            final[i] = max(final[i], sample[-1][0] + limit)
            if i == 1:
                hits = sum(
                    effects["S1"][v] == effects["S1"][codes[n + 1]] for _, n, v in early
                )
                assert hits == 4 + bit
    conflicts = {key: value for key, value in views.items() if len(value) > 1}
    assert counts == {"steady": 208, "transient": 48, "no grant": 32}
    assert len(conflicts) == 6
    assert any(
        names == {True: "01leaf", False: "07four"} and key[:3] == (663005, 2, 82)
        for key, names in conflicts.items()
    )
    assert final == {i: 104 if i == 0 else 98 for i in SHARP}
    print("Archived first cues", dict(counts), "ambiguous prefixes", len(conflicts))
    print("Last group needed", dict(final), "distinct scored paths", len(histories))
    return counts


def vary():
    """Cover every grant group in the interval, independent of phase."""
    counts = Counter()
    late = Counter()
    for (y, d), q, z, (a, b), g in product(
        ((0, 2), (1, 0)),
        range(8),
        range(2),
        ((0, 0), (2, 0), (4, 0), (6, 0), (8, 0), (0, 2)),
        range(64, 88),
    ):
        pairs = project(y, d, q, z, a, b, g)
        pages = list(dates(pairs))
        _, j, bit = opportunity(pages)
        counts[bit] += 1
        assert j >= 61
        moving = [v for _, n, v, _ in pages if n <= 62]
        assert all(TURN[a] == b for a, b in zip(moving, moving[1:])) and 7 not in moving
        steady = j + (0 if bit else 5)
        lag = pages[0][0] - 37
        assert steady + 9 + 2 + lag <= 104
        if steady + 9 + 4 + lag > 104:
            late[g] += 1
    assert counts == {False: 576, True: 4032}
    assert late == {86: 48, 87: 72}
    print("Projected first cues", dict(counts), "short Z follow-up", dict(late))
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
    vary()
