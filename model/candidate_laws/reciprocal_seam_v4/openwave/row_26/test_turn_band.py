"""Compare single angular statistic with free release in the independent metric."""

import json

import numpy as np
import pytest
from scipy.integrate import quad
from . import turn_band as t


def test_paths():
    for u, v in ((0.2, 0.25), (0.4, 0.5), (t.U, t.V)):

        def kernel(r):
            return 1 / (r * r * (1 - 2 * r * r) ** 1.5)

        norm = quad(kernel, u, v)[0]
        assert abs(norm - t.weights(u, v)) < 1e-12
        for name in t.PROFILES:
            expected = (
                quad(lambda r: t.direct(r, name, u, v) * kernel(r), u, v)[0] / norm
            )
            for sine in (0.35, 0.5, 0.8):
                obs = t.estimate(name, u, v, sine)
                assert abs(expected - obs["inferred"]) < 1e-8
    with pytest.raises(ValueError):
        t.weights(0.4, 0.71)


def test_weighted_mean_is_only_a_mean():
    doc = json.loads(t.OUT.read_bytes())
    new = t.report()
    assert doc["measured_slope"] is doc["measured_path"] is doc["measured_eta"] is None
    np.testing.assert_allclose(
        new["expected_eta_times_integral"], doc["expected_eta_times_integral"]
    )
    for name, row in doc["synthetic"].items():
        verify = new["synthetic"][name]
        for k in row:
            np.testing.assert_allclose(row[k], verify[k], atol=1e-8, rtol=0)
    ctl = doc["synthetic"]
    for name in ("inverse", "lapse_only", "conformal_plus"):
        assert abs(ctl[name]["inferred"] - 1) < 1e-8
    for name in ("spatial_only", "conformal"):
        assert abs(ctl[name]["inferred"]) < 1e-8
    assert np.allclose(ctl["conformal_plus"]["ends"], [2, 2])
    assert abs(ctl["inverse"]["rim_term"]) > 1


def test_one_sign_and_optical_formula():
    r = np.linspace(t.U, t.V, 403)
    for name in ("inverse", "conformal_plus"):
        m, n, grad = t.pulse(r, name, t.U, t.V)
        q = 1 - r * r
        d = t.direct(r, name)
        # Log variation of h at fixed optical radius, from the metric.
        y = -m / (r * q) - r * q * grad + r * r * n
        y_target = r * r / (t.U * (1 - t.U**2)) - 2 / r
        np.testing.assert_allclose(y, y_target, atol=1e-12)
        psi = q * (n - t.pulse(r, "inverse", t.U, t.V)[1])
        psi1 = q * (grad - t.pulse(r, "inverse", t.U, t.V)[2]) - 2 * r * psi / q
        np.testing.assert_allclose(
            d - m, r * r * (2 - 3 * r * r) * psi1 + 3 * r**3 * psi, atol=1e-12
        )
        if name == "conformal_plus":
            assert min(d - m) < 0 < max(d - m)
        else:
            assert max(abs(d - m)) < 1e-12


def test_finite_track():
    # Check the reported form against a metric integral with no angular samples.
    from math import atanh, sinh

    saved = json.loads(t.OUT.read_bytes())
    for receipt, result in zip(saved["samples"], t.intervals(), strict=True):
        u, v = result["radii"]
        start, length = atanh(u), atanh(v) - atanh(u)
        np.testing.assert_allclose(
            result["moment_bounds"], receipt["moment_bounds"], atol=1e-12, rtol=0
        )
        for tilt, (low, high) in zip((-0.2, 0.2), result["moment_bounds"], strict=True):

            def integrand(x):
                R = sinh(start + x)
                return 2 * R * (1 + tilt * (2 * x / length - 1)) / (1 - R * R) ** 1.5

            actual = quad(integrand, 0, length)[0]
            assert low < actual < high
        assert result["moment_bounds"][0][1] < result["moment_bounds"][1][0]
