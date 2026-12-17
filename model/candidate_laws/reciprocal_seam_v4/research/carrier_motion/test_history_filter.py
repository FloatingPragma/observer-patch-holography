"""Independent ordered contractions and clock tests for the settled Level 1 chart."""

from math import sqrt

import numpy as np
import pytest
from scipy.special import jv

from . import history_filter as hf
from . import sphere_band as band


def test_one_edge_and_real_time_phase():
    # The first graph has a nonconstant quadratic phase. A pair cancels
    # identically. Keeping only the linear delay preserves the triple.
    rng = np.random.default_rng(109)
    a, b, r = rng.standard_normal((3, 80))
    lhs = (a + r) ** 3 + (b - r) ** 3
    np.testing.assert_allclose(
        lhs, a**3 + b**3 + 3 * (a * a - b * b) * r + 3 * (a + b) * r * r, atol=1e-13
    )
    assert max(abs(lhs)) > 1
    assert max(abs((a + r) ** 3 + (-a - r) ** 3)) < 1e-13
    x, y = a, b
    np.testing.assert_allclose(x + (y - x) - y, 0, atol=1e-15)
    k = np.arange(-35, 36)
    vals = np.exp(1j * np.outer(a, k)) @ jv(k, 6)
    np.testing.assert_allclose(vals, np.exp(6j * np.sin(a)), rtol=1e-14)
    for delta in (0.1, 0.05, 0.025):
        cubic = 6 * (np.sin(delta * a) - delta * a) / delta**3
        assert np.max(abs(cubic + a**3)) < 0.051 * delta**2 * max(abs(a)) ** 5


def test_wick_triple_independent_complex_contractions():
    theta = np.array([0.45, 0.74, 1.02])
    p = np.array([0.11, 0.33, 0.56])
    c = np.exp(-1j * np.outer(np.arange(63), theta)) @ p
    lag = np.arange(-15, 16)
    w = jv(lag, 4)
    d = np.exp(-1j * (lag[:, None, None] - lag[None, :, None]) * theta) @ p
    # Enumerate all three stops. Replacing the second directed edge by
    # its conjugate would predict a different complex reading.
    brute = sqrt(6) * np.einsum("i,j,k,ij,jk->", w, w, w, d**2, d**2)
    wrong = sqrt(6) * np.einsum("i,j,k,ij,kj->", w, w, w, d**2, d**2)
    assert abs(brute - hf.response(c, 4, 15)[-1]) < 1e-12
    assert abs(brute - wrong) > 0.5
    assert abs(brute - hf.spectral_triple(theta, p, 4)) < 1e-7
    with pytest.raises(ValueError):
        hf.response(c[:30], 4, 15)
    with pytest.raises(ValueError):
        hf.propagate([[0.5, 0.5]], 1, 1)


def test_forecasts_precede_reserved_series():
    _, chart, series = hf.setup()
    i, j, target, _ = chart["seams"]
    held = series.pop(str(target))
    forecasts = [hf.forecast(chart, s, target, series[str(s)]) for s in [i, j]]
    c = hf.history.ordered(held)
    base = np.array([hf.response(c, d, 15) for d in [0, 1, 2, 4, 6]])
    assert np.max(abs(base[:, :2] - 1)) < 6.04e-7
    assert abs(base[0, 2] - sqrt(6)) < 1e-13 and 0.4389 < base[-1, 2] < 0.439
    for answer, info in forecasts:
        np.testing.assert_allclose(answer, base, atol=1.5e-10, rtol=0)
        assert info["local_mode_count"] == 26
        assert info["local_average_lower_from_fitted_lines"] >= sqrt(6) / 351
        assert info["local_spectral_repeat_error"] < 1e-10
        assert info["triple_error_from_probability_allowance"] < 0.032
    assert (
        forecasts[0][1]["local_ABA"][4] < 0.005
        and 0.048 < forecasts[0][1]["local_ABA"][5]
    )


def test_two_point_compression_and_shared_discrepancy():
    report = band.make()
    for name in ("surface", "bulk"):
        assert report["max_pair_discrepancy_" + name] < 1e-9
        for pair in report["comparisons"]:
            assert pair[name + "_allowance"] < 0.00061
            np.testing.assert_allclose(
                pair["observed_" + name + "_error"],
                report["predicted_error_both"],
                atol=1e-9,
                rtol=0,
            )
    assert 1.33 < report["opposite_pole_contrast_in_self_units"] < 1.34
    assert 0.106 < report["predicted_error_both"][1] < 0.107
    assert report["predicted_error_both"][-1] > 1.99
    assert 0.05116 < report["least_maximum_relative_line_error_free_clock"] < 0.05117


def test_unmixed_lines_and_composite_phases():
    rng = np.random.default_rng(81)
    m = rng.random((4, 4)) + 1j * rng.random((4, 4))
    basis = np.eye(16).reshape(4, 4, 16)
    injection = np.vstack((basis[0, 0], (basis[0, 1:] + basis[1:, 0]) / sqrt(2)))
    gram = band.wick(m)
    np.testing.assert_allclose(gram[:4, :4], injection @ np.kron(m, m) @ injection.T)
    assert gram[4, 4] == m[0, 0] ** 4
    assert not gram[4, :4].any() and not gram[:4, 4].any()
    # Independently minimize in frequency. For each possible monopole
    # the most favourable remaining three targets are the largest ones.
    _, chart, _ = hf.setup()
    theta, _ = hf.calibration(chart)
    fits = []
    for idx, r in enumerate(theta):
        multiplet = np.r_[r, np.delete(theta, idx)[-3:] / 3]
        best = (min(multiplet) + max(multiplet)) / 2
        fits.append(max(abs(multiplet / best - 1)))
    assert np.argmin(fits) == 0 and abs(min(fits) - 0.051162889592515) < 1e-13
