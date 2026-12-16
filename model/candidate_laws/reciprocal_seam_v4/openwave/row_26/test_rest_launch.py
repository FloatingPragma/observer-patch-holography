"""Compare the two-gain velocity test with the direct geodesic acceleration."""

from cmath import exp, sqrt
from fractions import Fraction

import pytest

from .front_average import inferred


def acceleration(t, a, b, r, x, y):
    """Initial equatorial four-velocity and Christoffel terms for the perturbed metric."""
    h = 1 - r**2
    f = h - 2 * t * (b / r + (a - b) * r)
    df = -2 * r - 2 * t * (-b / r**2 + a - b)
    gain = exp(-2 * t * a / (r * h))
    n2 = h * gain
    dn2 = gain * (-2 * r + 2 * t * a * (1 - 3 * r**2) / (r**2 * h))
    dt = sqrt((1 + x**2 + y**2) / n2)
    dr = x * sqrt(f)
    dphi = y / r
    return -f * dn2 * dt**2 / 2 + df * dr**2 / (2 * f) + r * f * dphi**2


def strength(a, b, r, x, y, drift=0):
    t = 1e-18j
    return -(r**2) * acceleration(t, a, b, r, x, y + drift * t).imag / t.imag


def test_velocity_and_blank_subtraction():
    for r in (0.25, 0.375, 0.5):
        x, y, drift = 0.7, -0.2, 0.15
        assert acceleration(0, 0, 0, r, x, y) == pytest.approx(r + y**2 / r)
        for a, b in ((1, 1), (0.4, -0.6), inferred(0, 1)):
            rest = a + 2 * (b - a) * r**2
            moving = rest + (a - b) * (1 - r**2) * x**2 + (a + 2 * b) * y**2
            assert strength(a, b, r, x, y) == pytest.approx(moving, abs=1e-13)
            assert strength(a, b, r, x, y, drift) == pytest.approx(
                moving - 2 * r * y * drift, abs=1e-13
            )


def test_opposite_gains_on_three_rims():
    a, b = inferred(0, 1)
    assert a == -b < 0
    u, w, v = Fraction(1, 4), Fraction(3, 8), Fraction(1, 2)
    ell = 2 * u * v
    for radius, denominator in ((u, 4), (w, 144), (v, 4)):
        y = ell / radius
        assert y**2 + 4 * radius**2 - 1 == Fraction(1, denominator)
        r = float(radius)
        assert strength(a, b, r, 0, float(y)) == pytest.approx(
            -a / denominator, abs=1e-13
        )
        assert strength(a, b, r, 0, 0) == pytest.approx(a * (1 - 4 * r**2), abs=1e-13)
        tuned = (1 - 4 * r**2 - 1 / a) ** 0.5
        assert strength(a, b, r, 0, tuned) == pytest.approx(1, abs=1e-13)
