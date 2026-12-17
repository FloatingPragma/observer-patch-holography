"""Independent mode normalizations, causal cuts and failure controls."""

from math import comb, pi

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from scipy.special import roots_gegenbauer

from . import observer_ball as b


def test_mode_norms_and_even_odd_inverse():
    def c(j):
        return comb(2 * j, j) / 4**j

    for ell in [0, 1, 2, 4, 9, 12]:
        alpha = ell + 1
        z, w = roots_gegenbauer(33, alpha)
        lat = np.arcsin(z)
        for m in range(22):
            n = m + ell
            j = m // 2
            u = b.radial(n, ell, lat)
            v = u / np.cos(lat) ** ell
            np.testing.assert_allclose(u, (-1) ** m * u[::-1], rtol=1e-10, atol=1e-10)
            if m % 2 == 0:
                assert abs(b.radial(n, ell, 0) - 1) < 1e-12
                a = c(j) / (2 * pi * (j + alpha) * c(j + alpha))
            else:
                assert abs(b.radial(n, ell, 1e-8) / 1e-8 - 1) < 1e-11
                a = (2 * j + 1) * c(j) / (pi * c(j + alpha))
            assert abs(2 * (n + 1) * a * (w @ v**2) - 1) < 1e-11
    with pytest.raises(ValueError):
        b.radial(2, 3, 0)


def test_global_reconstruction_on_both_sides():
    result = b.make()["cylinder"]
    assert result["independent_positive_modes"] == 5525
    assert result["paired_tests"] == 3125
    assert result["worst_spectral_error_in_4pi_squared_units"] < 2e-11
    assert result["missing_odd_error"] > 1.9
    assert result["half_period_orthogonality_error"] < 1e-13


def test_past_cone_meets_every_generator_and_nested_intervals():
    n, w = b.bearings(18)
    assert abs(sum(w) - 1) < 1e-13
    for t in [0.125, 0.6, 1, 1.3, 1.925]:
        x = np.array([0.2, 0.05, -0.25]) * min(t, 2 - t)
        u, _ = b.lightcut(t, x, n, 1.0)
        np.testing.assert_allclose(
            np.linalg.norm(x - u[:, None] * n, axis=1), t - u, rtol=1e-12
        )
        np.testing.assert_array_equal(u, b.lightcut(t, x, n, 2.0)[0])
        assert min(u) > 0 and max(u) < 1
        np.testing.assert_allclose(b.locate(n, u), np.r_[t, x], atol=1e-12)
    with pytest.raises(ValueError):
        b.lightcut(1.0, np.array([0, 0, 1]), n, 1.0)
    with pytest.raises(ValueError):
        b.locate(n[:3], u[:3])
    with pytest.raises(ValueError):
        b.locate(n, np.zeros(len(n)))


def test_inverse_on_radial_waves_off_centre():
    # Independent characteristic data g=F(0)-F(2u), so at radius r
    # the answer should be [F(t-r)-F(t+r)]/r.
    c, w = leggauss(160)
    for t, r in [(0.7, 0.15), (0.95, 0.75), (1.6, 0.35)]:
        beta = t - r * c
        u = (t * t - r * r) / (2 * beta)
        for k in [0.1, 1, 4, 15]:
            got = w @ (u / beta * (-2 * k * np.cos(2 * k * u)))
            expected = (np.sin(k * (t - r)) - np.sin(k * (t + r))) / r
            assert abs(got - expected) < 1e-11


def test_independent_delays_and_held_bearings():
    r = b.diamond()
    assert (
        max(
            r[key]
            for key in [
                "wave_error",
                "event_error",
                "reserved_cut_error",
                "transformed_position_time_error",
                "transformed_secant_velocity_error",
            ]
        )
        < 1e-11
    )
    assert r["wrong_bearing_error"] > 0.1 and r["missing_derivative_error"] > 1.25
    d = r["affine_instruments"]
    assert abs(d["origin_in_reference_units"] - 4 / 9) < 1e-11
    assert d["reserved_error"] < 1e-12 and d["changed_delay_error"] > 0.078
    z0, z1 = np.asarray(d["two_reference_readings"])
    y = (np.array(d["raw_target_marks"]) - z0) / (z1 - z0)
    # Independently fit a new origin on each of the five events, using
    # different axes. A known common scale was withheld.
    for row in y:
        assert abs(b.common_origin(row[[[2, 5], [1, 4]]]) - 4 / 9) < 1e-10
    with pytest.raises(ValueError, match="Unresolved"):
        b.common_origin([[0.5, 0.25], [0.25, 0.5]])
    with pytest.raises(ValueError, match="Unresolved"):
        b.common_origin(y[0, [[0, 3], [1, 4]]], sum_error=0.002)
