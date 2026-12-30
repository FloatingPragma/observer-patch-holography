"""Certify surveyed five-point spherical charts and test the held sixth observer."""

from fractions import Fraction as F
from itertools import permutations
from math import acos, cos, floor, prod, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
load = R["load"]
S = 10**14


def sign(order):
    return (-1) ** sum(i > j for k, i in enumerate(order) for j in order[k + 1 :])


def estimate(sites, ds, curvature):
    matrix = [[cos(sqrt(curvature * float(ds[i, j]))) for j in sites] for i in sites]
    return sum(
        sign(p) * prod(matrix[i][j] for i, j in enumerate(p))
        for p in permutations(range(len(sites)))
    )


def cosine_bounds(x2):
    # In [0,3) the cosine decreases, and the tail beyond n=13 alternates
    # with decreasing magnitudes. Enclose both sums on an integer grid.
    assert 0 <= x2 < 9
    term = total = F(1)
    for n in range(1, 14):
        term *= -x2 / (2 * n * (2 * n - 1))
        total += term
    high = total - term * x2 / (28 * 27)
    return floor(total * S), -floor(-high * S)


def matrix_bounds(ds, k0, k1):
    return {
        p: (cosine_bounds(k1 * v)[0], cosine_bounds(k0 * v)[1]) for p, v in ds.items()
    }


def det(sites, matrix):
    low = high = 0
    for p in permutations(sites):
        neg = sign([sites.index(i) for i in p])
        a = b = neg * S
        for u, v in zip(sites, p, strict=True):
            c, d = matrix[u, v]
            vals = (a * c, a * d, b * c, b * d)
            a, b = min(vals) // S, -((-max(vals)) // S)
        low += a
        high += b
    return low, high


def held_distances(anchors, target, last, ds, curvature):
    """Project both unit vectors on the span of the three common anchors."""

    def entry(i, j):
        return cos(sqrt(curvature * float(ds[i, j])))

    def determinant(rows):
        return sum(
            sign(p) * prod(rows[i][j] for i, j in enumerate(p))
            for p in permutations(range(3))
        )

    rows = [[entry(i, j) for j in anchors] for i in anchors]

    def project(home):
        vals = [entry(i, home) for i in anchors]
        coeffs = []
        for col in range(3):
            trial = [
                [vals[i] if col == j else v for j, v in enumerate(row)]
                for i, row in enumerate(rows)
            ]
            coeffs.append(determinant(trial) / determinant(rows))
        return coeffs, vals

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True))

    a, v = project(target)
    b, w = project(last)
    centre = dot(a, w)
    half = sqrt((1 - dot(a, v)) * (1 - dot(b, w)))
    return [acos(centre + h * half) / sqrt(curvature) for h in (1, -1)]


def check(level, dose):
    control = load(HERE / f"control-{level}.json.gz")
    held = load(HERE / f"sixth-{level}.json.gz")
    original = load(HERE.parents[2] / "late.json.gz")[str(level)]
    chart = {int(k): v for k, v in original["chart"].items()}
    sink, decoy, last = original["sink"], *original["standardSources"][2:4]
    accepted = rejected = 0
    for key, rows in held.items():
        for h, case in rows.items():
            train = control[key][h]
            sites = train["sites"]
            assert (
                len(sites) == 5
                and set(case["sites"]) == {last, *sites}
                and last not in sites
            )
            assert case["cuts"][0]["prefix"] == train["cuts"][0]["prefix"]
            ds = R["table"](train["cuts"][0], sites, chart, sink, dose)
            extra = R["table"](case["cuts"][0], case["sites"], chart, sink, dose)
            assert all(extra[p] == v for p, v in ds.items())
            # Locate only this candidate branch. The statements below use
            # certified signs at the endpoints, not floating-point signs.
            lo, hi = 1.0, 3.4
            assert estimate(sites, ds, lo) > 0 and estimate(sites, ds, hi) < 0
            for _ in range(25):
                mid = (lo + hi) / 2
                if estimate(sites, ds, mid) > 0:
                    lo = mid
                else:
                    hi = mid
            k0, k1 = (
                F(floor(lo * 100000) - 1, 100000),
                F(floor(hi * 100000) + 2, 100000),
            )
            assert det(sites, matrix_bounds(ds, k0, k0))[0] > 0
            assert det(sites, matrix_bounds(ds, k1, k1))[1] < 0
            band = matrix_bounds(extra, k0, k1)
            first = [i for i in sites if i != decoy]
            assert all(det(first[:n], band)[0] > 0 for n in range(1, 5))
            accepted += 1
            alternative = det([*first, last], band)
            assert alternative[0] > 0 or alternative[1] < 0
            rejected += 1
            target = original["target"]
            predictions = held_distances(
                [i for i in first if i != target],
                target,
                last,
                extra,
                float((k0 + k1) / 2),
            )
            print(
                level,
                dose,
                key,
                h,
                "K",
                float(k0),
                float(k1),
                "held Gram determinant",
                tuple(round(v / S, 6) for v in alternative),
                "predicted ranges",
                [round(v, 5) for v in predictions],
                "measured",
                round(sqrt(float(extra[target, last])), 5),
            )
    assert accepted == rejected == (3 if level == 1 else 7)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        for dose in (48, 96):
            check(level, dose)
