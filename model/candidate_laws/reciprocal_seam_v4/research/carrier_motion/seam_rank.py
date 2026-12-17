"""Exact range obstruction for every cut of the two recovered tables.

Use only the saved decimal positions to form squared ranges. Work from
the resulting distance matrix, with the coordinate columns in the fit
serving only as a three-vector test subspace.
"""

import json
from fractions import Fraction as Q
from itertools import combinations

import numpy as np

from .registration import HERE, digest

SCALE = 10**8
MINIMUM = Q(654, 1000)
LIMITS = (20, 19, 18, 15)
PREDICTION = "2a1718d6d601b95b113efbd67df3e230586c21d551ed2b43af0654b705ec12fc"


def exact(row):
    scaled = Q(row) * SCALE
    assert scaled.denominator == 1
    return scaled.numerator


def certificate(points, limit):
    # Positive definiteness of X'X - .654 I on centred columns, by
    # the three integer leading principal minors.
    n = len(points)
    columns = list(zip(*points, strict=True))
    sums = [sum(c) for c in columns]
    g = [
        [
            n * sum(u * v for u, v in zip(a, b, strict=True)) - sums[i] * sums[j]
            for j, b in enumerate(columns)
        ]
        for i, a in enumerate(columns)
    ]
    unit = n * SCALE**2
    fro2 = 2 * n * sum(g[i][i] for i in range(3))
    pair = 2 * sum(
        sum((a - b) ** 2 for a, b in zip(p, q, strict=True))
        for p, q in combinations(points, 2)
    )
    assert fro2 == n * pair
    for i in range(3):
        g[i][i] -= int(unit * MINIMUM)
    assert (unit * MINIMUM).denominator == 1
    (a, b, c), (_, d, e), (_, _, f) = g
    minors = [
        a,
        a * d - b * b,
        a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b,
    ]
    if min(minors) <= 0:
        raise ValueError("three directions unresolved")
    # ||B-B'|| <= delta*||D||_F + n delta^2/2. Square with positive margin.
    tol = Q(limit, 1000)
    room = MINIMUM - n * tol * tol / 2
    gap = room * room - tol * tol * Q(pair, SCALE**2)
    if room <= 0 or gap <= 0:
        raise ValueError("planar exclusion unresolved")
    return {
        "ordered_range_squares_scaled": pair,
        "positive_minors": minors,
        "tolerance_milli": limit,
        "gap_squared": [gap.numerator, gap.denominator],
    }


def velocities(matrices):
    # Input is three squared distance tables only. Coordinates from the
    # first table choose an otherwise arbitrary orthonormal frame.
    d0, d1, d2 = matrices
    n = len(d0)
    h = np.eye(n) - np.ones((n, n)) / n
    a, b, c = [-0.5 * h @ d @ h for d in matrices]
    z, f = np.linalg.eigh(a)
    if z[-3] < 0.6:
        raise ValueError("three initial directions required")
    x = f[:, -3:] * np.sqrt(z[-3:])
    q = (c - 2 * b + a) / 2
    slope = b - a - q
    s, u = np.linalg.eigh(q)
    if s[-1] < 0.1 or max(abs(s[:-1])) > 1e-6:
        raise ValueError("velocity Gram is not resolved at rank one")
    w = u[:, -1] * np.sqrt(s[-1])
    # S=y w' + w y', y=X d, V=w d' with d unit.
    y = (slope @ w - w * (w @ slope @ w) / (2 * s[-1])) / s[-1]
    axis = np.linalg.lstsq(x, y, rcond=None)[0]
    if abs(np.linalg.norm(axis) - 1) > 1e-5 or np.linalg.norm(x @ axis - y) > 1e-5:
        raise ValueError("mixed term conflicts with the fitted motion")
    return x, np.outer(w, axis), 3 * d0 - 8 * d1 + 6 * d2


def trajectory(rows):
    tables = []
    for i in range(4):
        # Python integers avoid overflow in squared distances.
        pts = [[exact(x) for x in p[i]] for p in rows]
        tables.append(
            [
                [sum((a - b) ** 2 for a, b in zip(x, y, strict=True)) for y in pts]
                for x in pts
            ]
        )
    a, b, c, d = tables
    residual = max(
        abs(3 * a[i][j] - 8 * b[i][j] + 6 * c[i][j] - d[i][j])
        for i, j in combinations(range(len(rows)), 2)
    )
    assert residual * 10**7 < 2 * SCALE**2
    x, v, _ = velocities(np.asarray(tables[:3], float) / SCALE**2)
    # Orient using the first positions only. Compare to separately
    # retained changes of position in this same frame at the final mark.
    known = np.array(rows, float).transpose(1, 0, 2)
    known -= known.mean(axis=1, keepdims=True)
    p, _, q = np.linalg.svd(x.T @ known[0])
    gap = np.linalg.norm((x + 4 * v) @ (p @ q) - known[-1], axis=1)
    assert max(gap) < 1e-6
    return {
        "fourth_squared_distance_residual_scaled": residual,
        "centred_coordinate_discrepancy_below": 1e-6,
    }


def make():
    file = HERE / "seam_paths.json"
    assert digest(file) == PREDICTION
    raw = json.loads(file.read_text(), parse_float=Q)
    frames = {}
    paths = {}
    for h, d in raw["estimates"].items():
        rows = d["positions"]
        assert len(rows) == 75
        paths[h] = trajectory(rows)
        frames[h] = [
            certificate([[exact(x) for x in p[i]] for p in rows], tol)
            for i, tol in enumerate(LIMITS)
        ]
    return {
        "forecast": PREDICTION,
        "coordinate_scale": SCALE,
        "gram_floor_milli": 654,
        "homes": frames,
        "paths": paths,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
