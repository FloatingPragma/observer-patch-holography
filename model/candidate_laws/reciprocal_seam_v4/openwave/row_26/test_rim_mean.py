"""Compare clock sampling with releases and a finite zero-pull control."""

import json
from math import exp, log, pi

import numpy as np
from scipy.integrate import quad

from . import rim_mean as rm

R, q = rm.R, rm.q


def mean(f):
    return quad(f, 0, R)[0]


def test_reference():
    data = rm.report()
    saved = json.loads(rm.OUT.read_bytes())
    for key, row in data.pop("targets").items():
        for k, value in row.items():
            np.testing.assert_allclose(
                value, saved["targets"][key][k], atol=1e-16, rtol=0
            )
    saved.pop("targets")
    np.testing.assert_allclose(
        data.pop("clock_gain"), saved.pop("clock_gain"), atol=1e-14
    )
    assert data == saved
    assert abs(mean(rm.weight) - 1) < 1e-14
    assert rm.weight(R) > 0


def test_finite_metric_and_lapse():
    # Static metrics F=h−2tm/r, N=q exp(t n). Differentiate direct
    # proper-interval ratios and the held release −F N'/N independently.
    eta = 0.71
    t = 0.002
    for key, row in rm.report()["targets"].items():
        dz = int(key[:2]) * log(int(key[-1])) / 6000
        moment = row["eta_spatial_moment"] / eta
        c = 5 * moment / R**5

        def f(x, r):
            return q(r) ** 2 - 2 * x * c * r**2 * q(r) ** 3

        def deriv(fn):
            return (fn(t) - fn(-t)) / (2 * t)

        dv = deriv(lambda x: 4 * pi * mean(lambda r: r**2 / f(x, r) ** 0.5))
        assert abs(eta * (-2 * q(R) / R) * dv - dz) < 2e-13
        for k in (0, 1, 2):

            def n(r):
                return k * 2 * c * (q(r) - q(r) ** 3 / 3) + 0.001

            def intervals(x, r):
                return log(q(R) * exp(x * n(R)) / (q(r) * exp(x * n(r))))

            def release(x, r):
                return f(x, r) * (-r / q(r) ** 2 - x * k * 2 * c * r**3 / q(r))

            clock = eta * mean(
                lambda r: rm.weight(r) * deriv(lambda x: intervals(x, r))
            )
            inward = (
                eta
                * mean(lambda r: r / q(r) * deriv(lambda x: release(x, r)))
                / (1 - q(R))
            )
            assert abs(rm.inward(dz, clock) - inward) < 5e-13
            assert abs(inward - (1 - k) * row["eta_inward_at_zero_clock"]) < 1e-13
            assert abs(clock - k * row["eta_clock_zero_inward"]) < 1e-13
            if k == 1:
                # For exact cancellation even at finite x use (log N)' = −r/F.
                for r in (R / 4, R / 2, R):
                    assert (
                        abs(deriv(lambda x: -r / f(x, r)) + 2 * c * r**3 / q(r)) < 1e-13
                    )
