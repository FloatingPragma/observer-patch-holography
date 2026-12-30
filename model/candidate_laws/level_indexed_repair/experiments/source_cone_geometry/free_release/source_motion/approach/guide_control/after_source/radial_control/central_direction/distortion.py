"""Bracket the minimum simultaneous relative length change for a flat 3D account."""

from fractions import Fraction as F
from itertools import product
from math import lcm, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
SCALE = 1_000_000


def positive_definite(matrix):
    """Bareiss elimination; each leading minor of the integral Gram matrix must be positive."""
    previous = 1
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            return False
        matrix = [
            [
                (pivot * matrix[i][j] - matrix[i][0] * matrix[0][j]) // previous
                for j in range(1, len(matrix))
            ]
            for i in range(1, len(matrix))
        ]
        previous = pivot
    return True


def tolerance(surveys, members):
    """Common true distances, each within the stated fraction of *every* measured table."""
    unit = lcm(*(v.denominator for ds in surveys for v in ds.values()))
    smallest = [
        [int(min(ds[i, j] for ds in surveys) * unit) for j in members] for i in members
    ]
    largest = [
        [int(max(ds[i, j] for ds in surveys) * unit) for j in members] for i in members
    ]
    reference = [[int(surveys[0][i, j] * unit) for j in members] for i in members]
    size = len(members)
    sign_sets = [(1, *s) for s in product((-1, 1), repeat=size - 1)]

    def obstruction(epsilon):
        upper = (SCALE + epsilon) ** 2
        lower = (SCALE - epsilon) ** 2
        # One full-rank interior endpoint for the interpolation to a singular Gram.
        assert all(
            largest[i][j] * lower
            <= reference[i][j] * SCALE**2
            <= smallest[i][j] * upper
            for i in range(size)
            for j in range(size)
        )
        for signs in sign_sets:

            def sq(i, j):
                return (
                    smallest[i][j] * upper
                    if signs[i] == signs[j]
                    else largest[i][j] * lower
                )

            gram = [
                [sq(0, i) + sq(0, j) - sq(i, j) for j in range(1, size)]
                for i in range(1, size)
            ]
            if not positive_definite(gram):
                return False
        return True

    ref_gram = [
        [reference[0][i] + reference[0][j] - reference[i][j] for i in range(1, size)]
        for j in range(1, size)
    ]
    assert positive_definite(ref_gram)
    lo, hi = SCALE * 7 // 100, SCALE * 4 // 10
    assert obstruction(lo) and not obstruction(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if obstruction(mid):
            lo = mid
        else:
            hi = mid
    assert obstruction(lo) and not obstruction(hi)
    return lo, hi


def common_3d_witness(tables, members, hi, budget):
    """Produce rational squared distances in a common 3-space at the rounded allowance."""
    sq = {
        (u, v): (max(t[u, v] for t in tables), min(t[u, v] for t in tables))
        for u in members
        for v in members
    }
    for partition in product((-1, 1), repeat=4):
        signs = dict(zip(members, (1, *partition), strict=True))
        d = {
            (u, v): (
                q[1] * (1 + hi) ** 2 if signs[u] == signs[v] else q[0] * (1 - hi) ** 2
            )
            for (u, v), q in sq.items()
        }
        origin, *others = members
        a = [
            [(d[origin, u] + d[origin, v] - d[u, v]) / 2 for v in others]
            for u in others
        ]
        for _ in range(3):
            pivot = a[0][0]
            if pivot <= 0:
                break
            a = [
                [a[i][j] - a[i][0] * a[0][j] / pivot for j in range(1, len(a))]
                for i in range(1, len(a))
            ]
        if len(a) != 1 or a[0][0] > 0:
            continue
        # Keep the base tetrahedron, and match the last point's three scalar
        # products with its basis. Its squared norm now has zero Schur residual.
        last = members[-1]
        for other in members[:-1]:
            d[other, last] -= a[0][0]
            d[last, other] = d[other, last]
        if all(
            lo * (1 - budget) ** 2 <= d[edge] <= up * (1 + budget) ** 2
            for edge, (lo, up) in sq.items()
        ):
            return d
    raise AssertionError("No certified 3D witness at requested rounded allowance.")


def main():
    all_limits = []
    held = {}
    landmarks = {}
    for dose in (96, 192):
        data = BASE["M"]["load"](HERE.parent / f"books{dose}.json.gz")
        for width, panel in data.items():
            for occ, arm in panel["trials"]["ring"].items():
                for label, row in arm["trials"].items():
                    ds = BASE["survey"](row, dose, panel["roster"])
                    members = tuple(row["survey"]["members"])
                    near = label.startswith("15/")
                    assert landmarks.setdefault(near, members) == members
                    held.setdefault(near, []).append(ds)
                    bounds = tolerance([ds], members)
                    all_limits.append(bounds)
                    if width == "18" and label.endswith("/1") and occ == "1":
                        near = label == "15/1"
                        print(
                            dose,
                            "near" if near else "far",
                            "minimum ppm bracket",
                            bounds,
                        )
    print(
        "minimum and maximum among 48 measured charts",
        min(all_limits),
        max(all_limits),
        "ppm",
    )
    assert len(all_limits) == 48 and min(all_limits)[0] > 70_000
    radii = {}
    for near, tables in held.items():
        assert len(tables) == 24
        members = landmarks[near]
        shared = tolerance(tables, members)
        planar = tolerance(tables, members[1:])
        witness = common_3d_witness(tables, members, F(shared[1], SCALE), F(88, 1000))
        radii[near] = witness[members[0], members[2]]
        print(
            "near" if near else "far",
            "all 24 surveys, common flat 3D centre and ports",
            shared,
            "common planar ports alone",
            planar,
            "ppm",
        )

    rn, rf = map(sqrt, (radii[True], radii[False]))
    print(
        "One 8.8% fixed nine-site chart per relative orientation. Near and far C-to-Y radii",
        rn,
        rf,
        "and attainable unconstrained Y-to-Y range",
        abs(rf - rn),
        rn + rf,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
