"""Conditional six-screen derivative and finite common-path control."""

from itertools import product
import json
from math import acos, acosh, atanh, cos, cosh, sin, sinh, sqrt, tanh
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
E = np.eye(3, dtype=int)
P = np.array(
    [
        [E[i], E[(i + 1) % 3] + sign * E[(i + 2) % 3]]
        for i, sign in product(range(3), (1, -1))
    ]
)
NORMALS = np.cross(P[:, 0], P[:, 1])
SLOPES = np.array([1, -2, 3, 4, -5, 6])
X, Y = np.array([1, 0, 1]), np.array([0, -1, -2])


def inverse(k):
    return np.array(
        [
            1.5 * (np.trace(k) - 2 * k[i, i] - 2 * sign * k[(i + 1) % 3, (i + 2) % 3])
            for i, sign in product(range(3), (1, -1))
        ]
    )


def chord(x, y, k):
    """Squared geodesic distance in normal coordinates on a space form."""
    a, b = np.linalg.norm(x), np.linalg.norm(y)
    if k == 0 or a * b == 0:
        return float((x - y) @ (x - y))
    r = sqrt(abs(k))
    c, s, inv = (cos, sin, acos) if k > 0 else (cosh, sinh, acosh)
    z = c(a * r) * c(b * r) + np.sign(k) * s(a * r) * s(b * r) * float(x @ y) / (a * b)
    return inv(min(1, z) if k > 0 else max(1, z)) ** 2 / abs(k)


def held(t):
    # The two redundant chords use opposite signed curvature contrasts.
    def d(x, y):
        return (
            sum(chord(p @ x, p @ y, t * k) for p, k in zip(P, SLOPES, strict=True)) / 6
        )

    o = X * 0
    z = X + Y
    h = -z / 2
    base = d(o, X) + d(o, Y)
    return np.array(
        [
            base - d(o, z) - d(X, Y) + d(X, z) + d(Y, z),
            4 * (base + 2 * d(o, h)) - d(X, Y) - 2 * (d(X, h) + d(Y, h)),
        ]
    )


def gap(t):
    """Curvature −t, unit axes. Lower bound on the common square minus the mean."""
    r = sqrt(t)
    a = atanh(tanh(r) / sqrt(2)) / (sqrt(2) * r)
    return 16 * (a - 0.5) ** 2 / 9


def report():
    six = NORMALS.T @ np.diag(SLOPES) @ NORMALS
    w = np.cross(X, Y)
    step = 1 / 10000
    derivative = (held(step) - held(-step)) / (2 * step)
    expected = int(w @ six @ w)
    assert max(abs(derivative * np.array([-3, 1.5]) - expected / 6)) < 2e-5
    return dict(
        scope="Synthetic signed curvature slopes. No changed v4 screens.",
        surface_slopes=SLOPES.tolist(),
        six_times_K=six.tolist(),
        held_w=w.tolist(),
        six_times_quadratic=expected,
        step=step,
        recovered=np.round(derivative * np.array([-3, 1.5]), 6).tolist(),
        minimum_square_gaps_at_curvature_minus_one_and_quarter=[
            gap(t) for t in (1, 0.25)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
