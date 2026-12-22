"""Screen observer comparison and independent curvature checks."""

import json
from math import cos, exp, sin, sqrt, pi
import numpy as np
import pytest
from . import order


def test_comparable_and_incomparable():
    data = order.report()
    saved = json.loads(order.OUTPUT.read_bytes())
    assert data["histories"] == saved["histories"]
    assert data["total"] == dict(writes=140, comparisons=303800, ordered=217020)
    bound = data["clock_bound"]
    assert bound["shorter_leg_measured_lower"] > 0.999987
    assert bound["conditional_duration_upper"] < 0.457
    assert bound["sharp_duration_upper"] < 0.41968
    assert bound["nominal_duration_upper"] < 0.28


@pytest.mark.parametrize("alpha", [-0.125, 0, 0.125])
def test_screen_warp(alpha):
    for u in np.linspace(-1, 1, 11):
        np.testing.assert_allclose(
            order.optical(alpha, u), order.optical(0, u), rtol=1e-14
        )
    r = order.geometry(alpha)
    # Numerical second derivatives in the latitude coordinate at the equator.
    # Proper-normal derivatives agree after division by the base scale squared.
    h = 0.0002
    N = exp(-alpha * sin(h) ** 2)
    d2N = 2 * (N - 1) / h**2
    d2W = 2 * (N * cos(h) - 1) / h**2
    np.testing.assert_allclose(
        r["einstein_a2"], [1 - 2 * d2W, d2N + d2W, d2N + d2W, -1], atol=1e-7
    )
    assert r["fixed_volume_area_leading"] == pytest.approx(
        3 * r["fixed_radius_volume_leading"]
    )
    assert r["screen_period"] == pytest.approx(order.GAMMA)


def test_sharp_bound_gradient():
    # S=asin(sin(eta-T/2)/cos(u)) is a smooth time on the travel diamond.
    for T in (0.76, 0.804):
        for x in np.linspace(-T / 2, T / 2, 11):
            for u in np.linspace(abs(x) - T / 2, T / 2 - abs(x), 11):
                assert abs(x) + abs(u) < pi / 2
                root = sqrt(cos(u) ** 2 - sin(x) ** 2)
                dt = cos(x) / root
                du = sin(x) * sin(u) / (cos(u) * root)
                assert dt > 0
                assert dt**2 - du**2 == pytest.approx(1 / cos(u) ** 2)
