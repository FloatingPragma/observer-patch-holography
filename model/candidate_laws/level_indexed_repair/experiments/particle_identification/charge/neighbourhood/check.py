"""Classify compact ternary harmonic stock weights around the reversed working bond."""

from collections import Counter
from functools import cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent),
    str(HERE.parents[5] / "experiments/mamenas_visser_formation"),
]
from read import calibrate  # noqa: E402
from reader import peer  # noqa: E402

L, R = 33358346, 33358363
LEVEL = 202
BLOCK = 4**10


@cache
def contacts(u):
    h, lane = divmod(u, 2)
    block, local = divmod(h, BLOCK)
    assert block == 15
    row = []
    for side in range(3):
        j, back = peer({}, 10, local, side)
        dest = block * BLOCK + j
        # No step reaches the root of this local tile. Compare directly with
        # the full-level recurrence, including the reciprocal door.
        assert peer({}, LEVEL, h, side) == (dest, back)
        assert peer({}, LEVEL, dest, back) == (h, side)
        row.append(2 * dest + 1 - lane)
    assert len(set(row)) == 3
    return tuple(row)


def working(u):
    h = u // 2
    # The five seed-source homes are multiples of 4**202 / 2**53; the
    # original central and beacon homes are 0 and 3. This tile contains none.
    assert h // BLOCK == 15 and 3 < h < 4**LEVEL // 2**53
    return h % 257 != 139


def pivots(equations):
    basis = {}
    for equation in equations:
        row = {u: 1 for u in equation}
        while row:
            k = min(row)
            a = row[k]
            if k not in basis:
                # Nonzero scalars in F3 are their own inverses.
                basis[k] = {v: a * b % 3 for v, b in row.items()}
                break
            for v, b in basis[k].items():
                value = (row.get(v, 0) - a * b) % 3
                if value:
                    row[v] = value
                else:
                    row.pop(v, None)
    return basis


def inspect(ball, known):
    adjacent = {v for u in ball for v in contacts(u)}
    rim = {v for v in adjacent - ball if working(v)}
    holes = {v for v in adjacent if not working(v)}
    checks = ball | rim
    # The other physical register lane gives an independent copy on the union
    # of these two balls: even their complete working equation sets are disjoint.
    assert checks.isdisjoint(u ^ 1 for u in checks)
    equations = [tuple(v for v in contacts(u) if v in ball) for u in sorted(checks)]
    basis = pivots(equations)
    free = sorted(ball - basis.keys())
    if free:
        (f,) = free
        solution = {f: 1}
        for k, row in sorted(basis.items(), reverse=True):
            solution[k] = -sum(b * solution[v] for v, b in row.items() if v != k) % 3
        assert all(sum(solution[u] for u in eq) % 3 == 0 for eq in equations)
        # Fix the same orientation as the independent 36-site public calibration.
        orientation = solution[32676866]
        assert orientation
        support = {u: x * orientation % 3 for u, x in solution.items() if x}
        assert support == known and Counter(support.values()) == {1: 18, 2: 18}
        assert solution[L] == solution[R] == 0
        # Imposing the missing working-neighbour equation at each of the three
        # charged outlet contacts would independently remove this direction.
        violating = {
            v for v in holes if sum(support.get(u, 0) for u in contacts(v)) % 3
        }
        assert violating == {32677315, 33358365, 33360935}
    return len(ball), len(rim), len(holes), len(basis), len(free)


def main():
    with gzip.open(HERE.parent / "books.json.gz", "rt") as f:
        reference = json.load(f)
    known, _ = calibrate(reference)
    chart = reference["rosters"][0]
    assert all(list(contacts(int(site))) == row[0] for site, row in chart.items())
    assert R in contacts(L) and L in contacts(R)
    assert contacts(33358366) == (33358363, 33358365, 33358361)
    assert [working(u) for u in contacts(33358366)] == [True, False, True]

    expected = {
        16: (430, 52, 2, 430, 0),
        20: (657, 62, 4, 657, 0),
        21: (719, 67, 5, 718, 1),
        40: (2510, 124, 9, 2509, 1),
        45: (3163, 139, 10, 3162, 1),
    }
    frontier = ball = {L, R}
    for radius in range(1, max(expected) + 1):
        frontier = {v for u in frontier for v in contacts(u) if working(v)} - ball
        ball = ball | frontier
        if radius in expected:
            result = inspect(ball, known)
            assert result == expected[radius]
            print(
                f"radius {radius}: variables, rim, collectors, rank, nullity = {result}"
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
