"""Six one-at-a-time controls, held distance signs and an independent midpoint test."""

import json
from math import acosh, cosh, sinh, sqrt

import numpy as np

from . import turned_screen as s


def test_basis_and_single_screen_control():
    pair = s.P.reshape(3, 2, 2, 3)
    for i, p in enumerate(pair):
        np.testing.assert_array_equal(sum(v.T @ v for v in p), 2 * s.E)
        np.testing.assert_array_equal(s.NORMALS[2 * i : 2 * i + 2] @ s.E[i], [0, 0])
    for j, n in enumerate(s.NORMALS):
        np.testing.assert_array_equal(s.inverse(np.outer(n, n)), 6 * np.eye(6)[j])
    np.testing.assert_array_equal(s.inverse(s.E), np.full(6, 1.5))
    assert min(s.inverse(np.diag([1, 0, 0]))) == -1.5


def test_held_geodesic_contrasts():
    old = json.loads(s.OUT.read_text())
    data = s.report()
    np.testing.assert_allclose(
        data.pop("recovered"), old.pop("recovered"), atol=3e-6, rtol=0
    )
    key = "minimum_square_gaps_at_curvature_minus_one_and_quarter"
    np.testing.assert_allclose(data.pop(key), old.pop(key), rtol=0, atol=2e-15)
    assert data == old
    assert data["six_times_quadratic"] == 68
    # Avoid loss of precision in the inverse cosine at tiny arguments.
    h = 1e-3

    def f(x):
        return (s.held(x) - s.held(-x)) / (2 * x)

    np.testing.assert_allclose(
        (4 * f(h / 2) - f(h)) / 3, [-68 / 18, 68 / 9], atol=2e-7, rtol=0
    )


def test_midpoint_residual():
    # In the unit hyperboloid rescale all radial coordinates by sqrt(t).
    def lift(x):
        r = np.linalg.norm(x)
        return np.r_[cosh(r), x * (sinh(r) / r if r else 1)]

    for t in (0.25, 1):
        mid = []
        for p in s.P:
            z = lift(sqrt(t) * p[:, 1]) + lift(sqrt(t) * p[:, 2])
            z /= sqrt(z[0] ** 2 - z[1:] @ z[1:])
            radial = np.linalg.norm(z[1:])
            mid.extend(z[1:] * (acosh(z[0]) / radial if radial else 1) / sqrt(t))
        projections = s.P.reshape(12, 3)
        _, residual, rank, _ = np.linalg.lstsq(projections, mid, rcond=None)
        assert rank == 3 and abs(4 * residual[0] / 6 - s.gap(t)) < 2e-15
    assert abs(s.gap(1e-5) / 1e-10 - 1 / 81) < 5e-7
