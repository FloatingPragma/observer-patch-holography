"""Nonuniform marker controls for the single-direction diamond comparison."""

from math import pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
import pytest
import sympy as sp

RATIO = 1 / 8


def layout(ratio):
    a, b = sqrt((1 - ratio**2) / 15), sqrt((1 - ratio**2) / 8)
    tips = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / sqrt(3)
    return np.vstack(([a, 0, 0, 0], np.column_stack((np.full(4, -a / 4), b * tips))))


def test_second_moments():
    h = sp.Symbol("h", positive=True)
    t = sp.Symbol("t")
    cross = 4 * sp.pi * (h / 2 - t) ** 3 / 3

    def avg(f):
        return sp.simplify(
            2 * sp.integrate(f * cross, (t, 0, h / 2)) / (sp.pi * h**4 / 24)
        )

    assert avg(1) == 1
    assert avg(t**2) == h**2 / 60
    assert avg((h / 2 - t) ** 2 / 5) == h**2 / 30
    offsets = layout(RATIO)
    assert max(abs(a[0]) + np.linalg.norm(a[1:]) + RATIO / 2 for a in offsets) < 0.478
    np.testing.assert_allclose(offsets.mean(axis=0), 0, atol=1e-16)
    cov = offsets.T @ offsets / len(offsets)
    np.testing.assert_allclose(
        cov, (1 - RATIO**2) * np.diag([1, 2, 2, 2]) / 60, atol=1e-15
    )
    assert np.linalg.matrix_rank(cov) == 4


def count(h, centre, tilt):
    """Flat diamond cubature exact for every quadratic, including cross terms."""
    x, w = leggauss(8)
    directions = np.vstack((np.eye(3), -np.eye(3)))
    terms = 0.0
    for z, weight in zip((x + 1) * h / 4, w * h / 4, strict=True):
        rad = h / 2 - z
        points = rad * sqrt(3 / 5) * directions
        for sign in (-1, 1):
            y = np.column_stack((np.full(6, sign * z), points)) + centre
            a, b, c, d = y.T
            marker = 1 + tilt * (
                2 * a
                - 3 * b
                + c
                - d
                + 5 * a * a
                + 6 * b * b
                + 4 * c * c
                + 2 * d * d
                + a * c
                - 2 * b * d
            )
            assert np.all(marker > 0)
            terms += weight * 4 * pi * rad**3 / 3 * marker.mean()
    return terms / (pi * h**4 / 24)


def infer(h, shift, tilt):
    full = count(h, np.zeros(4), tilt)
    short = np.mean([count(RATIO * h, h * c, tilt) for c in shift])
    return 18 * (full / short - 1) / ((1 - RATIO**2) * h * h)


def test_same_flat_geometry_false_positive_and_removal():
    for h in (0.08, 0.04, 0.02):
        for change in (-1, 1):
            assert abs(infer(h, layout(RATIO), change)) < 2e-10
            naive = infer(h, np.zeros((1, 4)), change)
            assert naive == pytest.approx(18 * change * (5 / 60 + 12 / 30), rel=1e-4)
        # Omitting the pole leaves a first moment −a/4 on the time axis.
        # For the linear term 2t its leading false signal scales as 1/h.
        without_pole = layout(RATIO)[1:]
        drift = without_pole.mean(axis=0) @ [2, -3, 1, -1]
        assert h * infer(h, without_pole, 1) == pytest.approx(
            -18 * drift / (1 - RATIO**2), rel=0.08
        )


def test_positive_curvature_with_exact_static_diamond():
    # Divide the physical four-volume by its Euclidean leading coefficient.
    # At static time t, the rim radius in unit de Sitter is tanh(h/2−|t|).
    x, w = leggauss(32)

    def normalized(h, k):
        if not k:
            return 1.0
        r = np.tanh(sqrt(k) * h * (1 + x) / 4) / sqrt(k)
        return 2 * (4 * pi / 3) * (h / 4) * (w @ r**3) / (pi * h**4 / 24)

    for k in (0.0, 0.75, 1.0, 1.2):
        values = []
        for h in (0.08, 0.04, 0.02, 0.01):
            p, q = normalized(h, k), normalized(RATIO * h, k)
            result = 18 * (p / q - 1) / ((1 - RATIO**2) * h * h)
            values.append(abs(result + 3 * k))
        assert values[-1] < 1e-4
        if k:
            assert np.all(np.array(values[1:]) < 0.251 * np.array(values[:-1]))
