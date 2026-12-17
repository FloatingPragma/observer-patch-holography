"""Independent transformations, causal controls and finite clock intervals."""

import numpy as np
import pytest

from . import rail_overlap as m


def test_registered_and_reference():
    data = m.make()
    assert data == m.read("rail_overlap")
    assert data["registered"]["words"] == 72
    f = data["supplied_reference"]
    assert f["max_held_Q_error"] < 1e-10 and f["held_Q_cut_count"] == 252
    assert min(f["min_future_slack"]) > 0
    r = f["five_anchor_control"]
    assert min(r["min_denominator"], r["min_future_slack"], r["normal_square"]) > 0
    assert r["first_five_error"] < 1e-10 and r["sixth_cut_change"] > 0.17
    g = f["rate_test"]
    np.testing.assert_allclose(g["fit_parameters"], [0, -1, 0, 0, 0], atol=1e-10)
    assert g["all_rate_ratio_error"] < 1e-10
    assert g["constant_rate_three_site_spread"] > 0.19
    assert g["four_rate_control"]["retained_ratio_error"] < 1e-10
    assert g["four_rate_control"]["fifth_ratio_change"] > 0.18


def test_new_boost_and_scale_without_shared_bearings():
    x = np.random.default_rng(9).uniform(-1, 1, (39, 4))
    v = 0.61
    gamma = 1 / np.sqrt(1 - v * v)

    def change(z):
        a, b, c, d = z.T
        return np.stack(
            [gamma * (a - v * d), -c, b, gamma * (d - v * a)], axis=-1
        ) * 1.7 + [0.2, 0.7, -0.44, 3]

    y = change(x)
    T, _ = m.fit(x[:6], y[:6])
    forecast, alpha = m.cast(x[6:], T)
    np.testing.assert_allclose(forecast, y[6:], atol=1e-11)
    np.testing.assert_allclose(alpha, 1 / 1.7, atol=1e-11)
    # Generated null rays from a separate point have the expected future orientation.
    H = m.bank(np.arange(12))
    target, _ = m.cast(x[12] + H, T)
    diff = target - change(x[12])
    np.testing.assert_allclose(
        np.linalg.norm(diff[:, 1:], axis=1), diff[:, 0], atol=1e-11
    )
    with pytest.raises(ValueError, match="time reversal"):
        m.fit(x[:6], y[:6] * [-1, 1, 1, 1])
    y[4, 2] += 0.001
    with pytest.raises(ValueError, match="interval ratios"):
        m.fit(x[:6], y[:6])
    x[2] = x[3]
    with pytest.raises(ValueError, match="independent"):
        m.fit(x[:6], y[:6])


def test_clock_interval_checks_and_nonparametric_ambiguity():
    data = m.read("rail_overlap")["supplied_reference"]["rate_test"]
    for r, b in zip(data["rest_references"].values(), [1.0, -0.5], strict=True):
        labels = np.array(r["optical_marks"])
        times = np.array(r["proper_durations"])
        # Independent 32-point quadrature of dt/W(t) on each reference interval.
        s, w = np.polynomial.legendre.leggauss(32)
        half = np.diff(labels) / 2
        t = labels[:-1, None] + half[:, None] * (s + 1)
        f = 1 / (r["first_slope_magnitude"] * (b - t))
        np.testing.assert_allclose(half * (f @ w), times, atol=1e-12)
        # Perturb reciprocal W by a polynomial derivative of zero integral in
        # all three bins. The optical cone and all proper intervals are preserved.
        variation = np.poly1d(np.poly(labels)).deriv()
        g = f + 0.00001 * variation(t)
        assert np.min(g) > 0 and np.max(abs(g - f)) > 1e-6
        np.testing.assert_allclose(half * (g @ w), times, atol=1e-12)
        times[2] *= 1.005
        with pytest.raises(ValueError, match="proper intervals"):
            m.calibrate((labels, times), b)
