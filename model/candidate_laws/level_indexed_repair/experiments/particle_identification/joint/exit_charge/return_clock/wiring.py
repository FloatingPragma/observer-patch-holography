"""Classify binary task signs using the physical exit calibration and return routes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE / "read.py"))
CAL = RETURN["PRIOR"]


def main():
    physical = CAL["load"](HERE / "books.json.gz")
    ring, rim = physical["ring"], physical["rim"]
    sites = ring + rim
    routes = []
    for i in (0, 3):
        row = physical["cases"][f"return/{i}"]
        hits = RETURN["contacts"](row, physical["roster"])
        path = [ring[i], *(v for _, v, _ in hits)]
        assert path == [ring[i], ring[i + 1], ring[i + 2], ring[i + 1], rim[i + 1]]
        routes.append([sites.index(u) for u in path])

    standard = CAL["load"](CAL["CHARGE"] / "buried_target/books.json.gz")
    # Each column gives the actual counts at that catcher for the six sources.
    columns = []
    for j in range(6):
        unit = [int(k == j) for k in range(6)]
        column = CAL["exit_calibration"](standard, unit, sites)
        counts = [n * 320 for n in column]
        assert all(n.denominator == 1 for n in counts)
        columns.append([int(n) for n in counts])
    counts_by_source = list(zip(*columns, strict=True))
    assert all(sum(row) == 320 for row in counts_by_source)

    # An unsigned route tagged by its side of the ring also cancels on six deposits.
    # Its actual source means disagree with the proposed constant tag on each side.
    side_gain = (1, 1, 1, -1, -1, -1)
    means = [
        Fraction(sum(n * d for n, d in zip(row, side_gain, strict=True)), 960)
        for row in counts_by_source
    ]
    assert means == [Fraction(d, 15) for d in (2, 3, 2, -2, -3, -2)]

    survivors = Counter()
    total = 0
    gaps = []
    for plus in product(range(4), repeat=6):
        ways = prod(comb(3, n) for n in plus)
        total += ways
        # Scale every gain by 3*320 to keep all source-mean comparisons integral.
        differences = [2 * n - 3 for n in plus]
        exterior = [320 * value for value in differences]
        interior = [
            sum(n * d for n, d in zip(row, differences, strict=True))
            for row in counts_by_source
        ]
        gain = interior + exterior
        largest_gap = max(
            abs(gain[u] - gain[v]) for route in routes for u, v in zip(route, route[1:])
        )
        if largest_gap:
            gaps.append(largest_gap)
        else:
            survivors[tuple(differences)] += ways
            a, b = differences[1], differences[4]
            assert differences == [2 * a - b, a, 2 * a - b, 2 * b - a, b, 2 * b - a]
    assert min(gaps) == 112  # 112/(3*320) = 7/60 of one signed task unit.
    assert total == 2**18
    flat = {p: n for p, n in survivors.items() if len(set(p)) == 1}
    differentiated = {p: n for p, n in survivors.items() if len(set(p)) > 1}
    pos = (3, 1, 3, -3, -1, -3)
    neg = tuple(-d for d in pos)
    assert flat == {(d,) * 6: comb(3, (d + 3) // 2) ** 6 for d in (-3, -1, 1, 3)}
    assert differentiated == {pos: 9, neg: 9}
    assert {p for p in survivors if sum(p) == 0} == {pos, neg}
    assert sum(flat.values()) == 1460
    # Recover the actual locally priced inventory at every cut for both orientations.
    for p in (pos, neg):
        f = [Fraction(d, 3) for d in p]
        inside = [f[1]] * 3 + [f[4]] * 3
        for i, route in zip((0, 3), routes, strict=True):
            row = physical["cases"][f"return/{i}"]
            events, _ = CAL["track"](row, physical["roster"], sites, inside + f)
            assert events == [({sites[j]: inside[i]}, {sites[j]: 1}) for j in route]
    print(
        "262,144 binary task assignments: 1,460 follow both returns with a flat gain;"
    )
    print(
        "18 distinguish the arms, nine per orientation, all with returned gains +1/3 and -1/3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the return-meter classification.")
    main()
