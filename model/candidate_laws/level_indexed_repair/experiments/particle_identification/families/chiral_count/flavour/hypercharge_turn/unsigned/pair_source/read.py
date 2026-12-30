"""Reconstruct unordered paid exits and verify the unsigned mixed-roster bound."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[5] / "photon/static_response"
PAIR = STATIC / "target_work/paired_releases/books.json.gz"
ROOTS = run_path(str(STATIC / "mass_support/one_grant/read.py"))["roots"]
DONORS = list(combinations(range(6), 2))


def load(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def exits(frame, donors, doors, sites, chart):
    debits, credits = Counter(), Counter()
    caught = []
    for i, u in enumerate(sites):
        stock = int(i < 6) + int(i in donors)
        hand = doors[i] if i < 6 else None
        for code in bytes.fromhex(frame.get(str(i), "")):
            if code < 3:
                assert stock >= 2 and code == hand and i < 6
                debits[u, chart[str(u)][0][code]] += 1
                hand = (hand + 1) % 3
                stock -= 1
            else:
                assert 3 <= code < 6
                credits[chart[str(u)][1][code - 3], u] += 1
                stock += 1
        if 6 <= i < 12 and stock == 1:
            caught.append(i - 6)
        else:
            assert stock == int(i < 6)
    assert set(map(int, frame)) <= set(range(len(sites)))
    assert debits == credits and len(caught) == 2
    return tuple(caught)


def ring_doors(h, archive):
    sites, chart = archive["sites"], archive["chart"]
    return tuple(chart[str(sites[i])][0].index(
        (sites[(i - 1) % 6], sites[(i + 1) % 6], sites[i + 6])[value]
    ) for i, value in enumerate(h))


def audit():
    big, small = load(PAIR), load(HERE / "level1.json.gz")
    physical = list(product(range(3), repeat=6))
    recurrent = {ring_doors(h, big): (j, h) for j, h in enumerate(ROOTS())}
    assert len(recurrent) == len(small["trials"]) == 320
    indices = list(combinations_with_replacement(range(6), 2))
    panels = {regime: {d: Counter() for d in (1, 2, 3)}
              for regime in ("all", "recurrent")}
    for doors, row in zip(physical, big["pairs"], strict=True):
        mate = recurrent.get(doors)
        if mate is not None:
            j, h = mate
            small_doors = ring_doors(h, small)
            assert len(small["trials"][j]) == len(DONORS)
        for k, donors in enumerate(DONORS):
            landed = exits(row[indices.index(donors)], donors, doors, big["sites"], big["chart"])
            d = min(donors[1] - donors[0], 6 + donors[0] - donors[1])
            bins = tuple(sorted(v % 3 for v in landed))
            panels["all"][d][bins] += 1
            if mate is not None:
                assert landed == exits(small["trials"][j][k], donors, small_doors,
                                       small["sites"], small["chart"])
                panels["recurrent"][d][bins] += 1
    for regime, table in panels.items():
        rates = {}
        for d, panel in table.items():
            rates[d] = [F(sum(n for k, n in panel.items() if k.count(i) == 1),
                          panel.total()) for i in range(3)]
            assert len(set(rates[d])) == 1
        mixed = [(2 * a + 9 * b) / 11 for a, b in zip(rates[1], rates[3], strict=True)]
        if regime == "recurrent":
            assert [rates[d][0] for d in (1, 2, 3)] == [F(23, 40), F(43, 80), F(29, 60)]
            assert mixed == [F(1, 2)] * 3
            null = {k: F(2, 11) * F(table[1][k], table[1].total())
                      + F(9, 11) * F(table[3][k], table[3].total()) for k in table[1]}
            assert null == {(i, j): F(1, 12) if i == j else F(1, 4)
                            for i, j in combinations_with_replacement(range(3), 2)}
            for signs in product((-1, 1), repeat=3):
                moment = sum(weight * signs[i] * signs[j] for (i, j), weight in null.items())
                assert moment == int(len(set(signs)) == 1)
            # Check the quadratic form and its extremal mixtures on rational probes.
            for counts in product(range(13), repeat=3):
                if sum(counts) != 12:
                    continue
                pop = [F(v, 12) for v in counts]
                t = [1 - 2 * v for v in pop]
                moment = sum(w * t[i] * t[j] for (i, j), w in null.items())
                assert moment == (1 - sum(v * v for v in pop)) / 6
                assert 0 <= moment <= F(1, 9)
                assert (moment == 0) == (max(pop) == 1)
                assert (moment == F(1, 9)) == (min(pop) == F(1, 3))
            for spread, threshold in [(F(0), F(1, 4)), (F(1, 9), F(2, 9))]:
                pure_low = 1 - 3 * threshold / 4
                mixed_high = F(5, 8) + 3 * spread / 8 + 3 * threshold / 4
                assert pure_low == mixed_high
        else:
            assert mixed == [F(3800, 8019)] * 3
        print(regime, "exactly-one probability per bin:", mixed[0])
    print("4,800 held complete Level 1 trials match bounded Level 202 exit by exit.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
