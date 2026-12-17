"""Invert the ten chord lengths without imposing symmetries on the four-metric."""

import json
from itertools import combinations_with_replacement
from math import sqrt

import numpy as np

from . import overlap as o

COORDS = tuple(combinations_with_replacement(range(4), 2))
GAMMA = 9 / 7


def normal(x, d, y):
    return sqrt(d / (y - x)) / (d + x - y), GAMMA * x / sqrt(
        y * (y - x) * (GAMMA**2 * x - y)
    )


def components(row):
    return [(1 + (i != j)) * row[i] * row[j] for i, j in COORDS]


def spread(a, k, b, m, *, symmetric=False):
    # Three unit-coordinate tangents, 60 degrees apart, on every plane.
    directions = []
    planes = ((a, k, 0), (a, k, np.pi / 2), (-a, k, np.pi / 4), (b, m, 0))
    if symmetric:
        planes = tuple(
            (sign * h, r, theta)
            for h, r in ((a, k), (b, m))
            for sign in (1, -1)
            for theta in (0, 2 * np.pi / 3, 4 * np.pi / 3)
        )
    for h, r, theta in planes:
        base = np.array([h, 1, r * np.cos(theta), r * np.sin(theta)])
        base /= np.linalg.norm(base)
        cross = np.array([0, 0, -np.sin(theta), np.cos(theta)])
        for angle in (0, np.pi / 3, 2 * np.pi / 3):
            directions.append(components(base * np.cos(angle) + cross * np.sin(angle)))
    rev = np.linalg.pinv(directions)
    assert np.max(abs(rev @ directions - np.eye(10))) < 1e-8
    return float(abs(rev).sum(axis=1).max())


def solve(x, d, y):
    (a, k), (c, t), (b, m) = [normal(xi, di, y) for xi, di in zip(x, d, strict=True)]
    ell = sqrt(2) * k
    vectors = np.array(
        [
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [0, 0, 1, -1],
            [a, 1, k, k],
            [a, 1, k + 1, k],
            [a, 1, k, k + 1],
            [-a, 1, 0, ell],
            [-a, 1, 1, ell - 1],
            [b, 1, m, 0],
            [b, 1, m, 1],
            [c, 1, t, 0],
        ]
    )
    indices = [0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 1]
    lengths = []
    for vec, i in zip(vectors, indices, strict=True):
        _, z, p, q = vec
        lengths.append(p * p + q * q + z * z / y - z * z / (y - x[i]))
    assert min(lengths) > 0
    # Normalize each tangent in the coordinate basis before conditioning.
    scale = (vectors**2).sum(axis=1)
    design = np.array([components(v) for v in vectors]) / scale[:, None]
    data = np.array(lengths) / scale
    rev = np.linalg.inv(design[:10])
    est = rev @ data[:10]
    return {
        "depth": y,
        "metric": est.tolist(),
        "twelve_tangents_gain": spread(a, k, b, m),
        "symmetric_gain": spread(a, k, b, m, symmetric=True),
        "max_component_gain": float(abs(rev).sum(axis=1).max()),
        "held_normalized_error": float(design[10] @ est - data[10]),
        "eigenvalues": np.linalg.eigvalsh(matrix(est)).tolist(),
    }


def matrix(values):
    g = np.zeros((4, 4))
    for (i, j), n in zip(COORDS, values, strict=True):
        g[i, j] = g[j, i] = n
    return g


def run():
    receipts = json.loads((o.HERE / "overlap.json").read_text())
    x = np.array(o.RIMS) ** 2
    out = {"manifest": receipts["manifest"], "components": COORDS}
    for j, key in enumerate(("exchange", "fair")):
        d = 1 - x if j == 0 else np.ones(3)
        measured = np.array(
            [[float(a.mid) for a in o.parameters(r, j, 0)] for r in receipts["counts"]]
        )
        out[key] = {
            "ideal": [solve(x, d, y) for y in o.DEPTHS],
            "calibration_estimate": [solve(*measured.T, y) for y in o.DEPTHS],
        }
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
