"""Stationary control geometries only. No field equation or area calibration."""

from math import sqrt

import numpy as np
import pytest
import sympy as sp

from .crossing_rays import grazing


def test_independent_radial_and_tilted_components():
    r, z = sp.symbols("r z", positive=True)
    h = 1 - r**2
    a = 1 / (2 * h)
    m, n = (sp.Function(x)(r) for x in ("m", "n"))
    f, log_slope = h - 2 * z * m / r, -r / h + z * n.diff(r)
    # Static Ricci in the orthonormal frame, log_slope = d log N / dr.
    j = f * (log_slope.diff(r) + log_slope**2) + log_slope * f.diff(r) / 2
    tt = j + 2 * f * log_slope / r
    rr = -j - f.diff(r) / r
    tang = (1 - f) / r**2 - (f.diff(r) / 2 + f * log_slope) / r
    trace = -tt + rr + 2 * tang

    def delta(x):
        return x.diff(z).subs(z, 0)

    d = delta(r**2 * f * log_slope)
    rest = delta(tt + trace / 2)
    tilted = delta((2 + a) * tt + a * rr + tang + trace / 2)
    assert sp.cancel(r**2 * rest - 2 * m.diff(r)) == 0
    assert sp.cancel(r**2 * tilted - (d + 4 * m).diff(r)) == 0
    radial = delta(3 * tt + 2 * rr + trace / 2)
    transverse = delta(3 * tt + 2 * tang + trace / 2)
    assert sp.cancel((radial - 3 * rest) * r**3 - 4 * (d - m)) == 0
    assert sp.cancel((1 - a) * rest + a * radial + transverse - 2 * tilted) == 0


@pytest.mark.parametrize("radius", [0.25, 0.5])
def test_rim_readings_from_integrated_grazing_rays(radius):
    # Finite symmetric samples of the synthetic unit-mass control.
    def observations(z, angle):
        (left, low), (right, high) = grazing(radius, z, "static", angle)
        return np.array([(left + right) / angle**2, (high - low) / (2 * angle)])

    def first(step, angle):
        return (observations(step, angle) - observations(-step, angle)) / (2 * step)

    b, bearing = (4 * first(0.0005, 0.001) - first(0.001, 0.002)) / 3
    q = sqrt(1 - radius**2)
    m = -(q**2) * (b + radius * q * bearing)
    d = -b - 2 * m
    assert (d, m, d + 6 * m) == pytest.approx((1, 1, 7), abs=2e-7)


def test_same_endpoint_controls_and_sharp_extremizers():
    x = sp.Symbol("x", real=True)  # fraction of the radial interval
    pulse = 16 * x**2 * (1 - x) ** 2
    for m, w, centre in [
        (1 + pulse, sp.Integer(5), -3),
        (sp.Integer(1), 5 - 2 * pulse, -1),
    ]:
        d, j = w - 4 * m, w + 2 * m
        for end in (0, 1):
            assert (d.subs(x, end), j.subs(x, end)) == (1, 7)
        assert d.subs(x, sp.Rational(1, 2)) == centre
        assert (m.diff(x) == 0) != (w.diff(x) == 0)
        assert (
            sp.expand(j.diff(x)).subs(x, sp.Rational(1, 4))
            * j.diff(x).subs(x, sp.Rational(3, 4))
            < 0
        )

    # Same J slope and inner D, both signs satisfied. Uniform bounds attained.
    for m, w, slope in [(1 + x / 2, sp.Integer(5), -2), (sp.Integer(1), 5 + x, 1)]:
        assert m.diff(x) >= 0 and w.diff(x) >= 0
        assert (w + 2 * m).diff(x) == 1
        assert (w - 4 * m).diff(x) == slope
