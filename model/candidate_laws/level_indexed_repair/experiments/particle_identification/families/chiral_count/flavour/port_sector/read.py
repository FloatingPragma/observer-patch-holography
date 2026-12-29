"""Match paid two-source records to the single-grant flavour mounting."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[3] / "photon/static_response"
PAIRED = STATIC / "target_work/paired_releases"
SOLO = STATIC / "mass_support/one_grant"


def load(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def recover(frame, sources, sites, chart):
    sent, received = Counter(), Counter()
    holdings = [int(i < 6) + sources.count(i) for i in range(24)]
    for key, raw in frame.items():
        i = int(key)
        for op in bytes.fromhex(raw):
            assert 0 <= op < 6
            if op < 3:
                sent[i, sites.index(chart[str(sites[i])][0][op])] += 1
                holdings[i] -= 1
            else:
                received[sites.index(chart[str(sites[i])][1][op - 3]), i] += 1
                holdings[i] += 1
    assert received == sent
    assert holdings[:6] == [1] * 6 and holdings[12:] == [0] * 12
    assert all(n in (0, 1) for n in holdings[6:12])
    landed = tuple(i for i, n in enumerate(holdings[6:12]) if n)
    assert len(landed) == len(sources)
    return landed


def measurements():
    bank = load(PAIRED / "books.json.gz")
    solo = load(SOLO / "level202.json.gz")
    lab = run_path(str(SOLO / "read.py"))
    trees = lab["roots"]()
    sites, chart = bank["sites"], bank["chart"]
    assert sites[:12] == solo["names"][:12]
    doors = [[sites.index(v) for v in chart[str(sites[i])][0]] for i in range(6)]
    assert all(doors[i] == solo["chart"][i][0] for i in range(6))
    cases = [lab["book"](b, solo["chart"], solo["ticks"])[0] for b in solo["books"]]
    states = dict(zip(product(range(3), repeat=6), range(729), strict=True))
    pair_index = list(combinations_with_replacement(range(6), 2))
    singles, pairs = Counter(), {pair: Counter() for pair in combinations(range(6), 2)}
    for n, tree in enumerate(trees):
        order = [((i - 1) % 6, (i + 1) % 6, 6 + i) for i in range(6)]
        physical = tuple(doors[i].index(order[i][tree[i]]) for i in range(6))
        index = states[physical]
        for i in range(6):
            observed = recover(bank["singles"][index][i], (i,), sites, chart)
            for trial in solo["runs"].values():
                _, path = lab["strand"](cases[trial[6 * n + i]], tree, i)
                assert observed == (path[-1] - 6,)
            singles[observed[0] % 3, i] += 1
        for pair, counts in pairs.items():
            raw = bank["pairs"][index][pair_index.index(pair)]
            landed = recover(raw, pair, sites, chart)
            counts[tuple(sorted(v % 3 for v in landed))] += 1
    for j, i in product(range(3), range(6)):
        assert singles[j, i] == (160 if j == i % 3 else 80)
    for (a, b), counts in pairs.items():
        for j in range(3):
            assert sum(k.count(j) * v for k, v in counts.items()) == (
                singles[j, a] + singles[j, b]
            )
    return singles, pairs


def check_modes():
    singles, pairs = measurements()
    outputs = list(combinations_with_replacement(range(3), 2))
    for donors, expected in (
        ((0, 1), [14, 148, 64, 14, 64, 16]),
        ((3, 4), [14, 148, 64, 14, 64, 16]),
        ((0, 4), [28, 110, 74, 28, 74, 6]),
        ((0, 2), [28, 74, 110, 6, 74, 28]),
    ):
        assert [pairs[donors][k] for k in outputs] == expected
    forecast = [F(singles[j, 0] * singles[j, 1], 320) for j in range(3)]
    actual = [pairs[0, 1][j, j] for j in range(3)]
    assert forecast == [40, 40, 20] and actual == [14, 14, 16]
    # If all errors <= e, |2*observed_2 - observed_0| <= 3e.
    assert abs(2 * actual[2] - actual[0]) == 3 * 6
    assert max(abs(F(1, 2) * x - y) for x, y in zip(forecast, actual)) == 6
    for donors, crossings in (((0, 1), 212), ((0, 4), 184)):
        panel = pairs[donors]
        assert sum(v for k, v in panel.items() if k.count(0) == 1) == crossings
        assert 2 * panel[0, 0] + crossings == 240
    best = sum(max(pairs[0, 1][k], pairs[0, 4][k]) for k in outputs)
    assert F(best, 640) == F(23, 40)
    print(
        "All 15 pair means across 320 openings equal the corresponding sums of single means."
    )
    print(
        "Collision counts (14,14,16) require >=6/320 absolute rate error at one label."
    )
    print("One deposit on either side of the same outlet cut: 212 vs 184 of 320.")
    print(
        "Identical single-label columns for donors 1,4; paired with 0: 23/40 correct."
    )


def sectors():
    by_degree = Counter()
    for n in range(6):
        for picks in combinations(range(5), n):
            colour = sum(i < 3 for i in picks)
            weak = n - colour
            by_degree[n, colour, weak] += 1
            triality = -colour % 3
            w = (-1) ** weak
            zr = F(1) if triality == 0 else F(-1, 2)
            mixed = (1 - zr - w + w * zr) / 3
            assert mixed == int(triality != 0 and weak % 2)
            if n in (2, 3):
                assert mixed == F(1 - w, 2)
    assert {k: v for k, v in by_degree.items() if k[1] % 3 and k[2] % 2} == {
        (2, 1, 1): 6,
        (3, 2, 1): 6,
    }

    # Half of each separate charge vs half of a joint and half of neither.
    # Both have the same separate real visibilities; product drive distinguishes.
    def vis(parts):
        return tuple(sum(F(v[i], 2) for v in parts) for i in range(3))

    colour, weak, both, neither = [
        (z, w, z * w) for z, w in ((F(-1, 2), 1), (1, -1), (F(-1, 2), -1), (1, 1))
    ]
    assert vis((colour, weak)) == (F(1, 4), 0, F(-3, 4))
    assert vis((both, neither)) == (F(1, 4), 0, F(3, 4))
    print(
        "One joint six-dimensional exterior multiplet at degree 2, its conjugate at degree 3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    sectors()
    check_modes()
