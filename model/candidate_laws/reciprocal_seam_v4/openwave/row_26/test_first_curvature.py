"""Use the geometric volume integral, an analytic margin and a false capacity match."""

import json
from fractions import Fraction as Q
from math import pi, sin

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import spherical_jn

from . import first_curvature as f


def test_normalized_kernel():
    r, ell = sp.symbols("r ell", positive=True)
    w = 4 * sp.pi * r**2 * (ell**2 - r**2) / (2 * ell)
    c = sp.integrate(w, (r, 0, ell))
    assert sp.simplify(c - 4 * sp.pi * ell**4 / 15) == 0
    assert sp.simplify(sp.integrate(w * r**2, (r, 0, ell)) / c - 3 * ell**2 / 7) == 0
    for x in (0.05, 0.2, 0.5, 1.25):
        radial = quad(lambda t: 15 * t * (1 - t * t) * sin(t * x) / (2 * x), 0, 1)[0]
        assert abs(radial - 15 * spherical_jn(2, x) / x**2) < 1e-14
        assert 1 - x**2 / 14 <= radial <= 1
    assert 2 * 25 * Q(3, 7) / 6 / Q(15, 16) ** 2 == Q(256, 63)


def test_packets_and_independent_floor():
    data = f.receipt()
    assert data == json.loads(f.OUT.read_text())
    for ell, threshold in [(1 / 8, 5.04e-5), (1 / 4, 0.000644)]:
        arm = data["arms"][str(ell)]
        assert arm["modular_floor"] > threshold
        assert arm["point_slope_lower"] < arm["observed_window_slope"] < data["point"]
        for j, d in enumerate((0, 2, -1)):
            _, waves = f.rays(d, 2, 6)
            expected = np.array([0, 1, 0, 0, 0, 0.0])
            expected[3:] = np.cross(
                {0: [1, 0, 0], 2: [0, 0, 1], -1: [0, 0, -1]}[d], expected[:3]
            )
            np.testing.assert_allclose(waves.sum(0), expected * 15 / 16, atol=1e-13)
            assert abs(arm["quadrature"][j] - f.integ(d, 7, ell)) < 1e-9
        x, y, z = arm["quadrature"]
        assert 1 - 256 * ell**2 / 63 <= x <= 1 and y > x and abs(z) < 1e-10
        assert 2 * pi * f.moment(ell) * data["point"] * x > arm["modular_floor"]


def test_saturated_capacity_is_the_wrong_sign():
    # Ordinary bound holds to both sides and is tight at the reference.
    # Entropy slope s=1, area slope a=1, η=1. Reversing a instead gives
    # stationarity of the sum. Neither assignment comes from geometry.
    for t in (Q(-1, 4), Q(0), Q(1, 4)):
        s = 1 + t
        ordinary = 1 + t + t * t
        edge = 1 - t - t * t
        assert s <= ordinary and s + edge <= 2
        if t > 0:
            assert s + ordinary > 2 and s > edge
