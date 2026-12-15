"""Check the pulse power from static proper-clock data and admissible filters."""

import json
from math import atanh, exp, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import incoming as a


def test_receipt_and_discriminant():
    r = a.report()
    held = json.loads(a.OUT.read_text())
    for x, y in zip(r["stations"], held["stations"], strict=True):
        assert x["last_static"] < -0.17 and x["empty_window_peak"] == 0.0
        answers = x["readings"]
        for j, row in enumerate(answers):
            np.testing.assert_allclose(
                row["slopes"], y["readings"][j]["slopes"], atol=1e-14, rtol=1e-7
            )
            if j < 3:
                assert row["inferred_energy"] == pytest.approx(
                    r["source_energies"][j], rel=1e-10
                )
        assert 0.60 < answers[3]["inferred_energy"] / r["source_energies"][3] < 0.61
        assert answers[0]["local_power"][1] < 1e-17
        assert answers[1]["local_power"][1] > 6
        assert np.allclose(x["blank"], (1 + exp(-0.5)) / 2)
    assert r["measured_range_response"] is r["eta"] is None
    np.testing.assert_allclose(r["blank_variances_q1"], a.bank(192)[3], rtol=1e-8)


def test_local_clocks():
    for x in (0.25, 0.29, 0.375, 0.41, 0.5):
        q = sqrt(1 - x * x)
        for b in a.s.p.WIDTHS:
            left, right = [q * (np.log1p(t / a.s.p.M0) - atanh(x)) for t in (-b, b)]

            def power(s):
                def y(z):
                    return a.trace(z / q, x, b)

                h = 1e-6
                return (
                    (8 * (y(s + h) - y(s - h)) - (y(s + 2 * h) - y(s - 2 * h)))
                    / (12 * h)
                ) ** 2

            value = q * quad(power, left, right, epsrel=1e-8)[0]
            assert 4 * pi * x * x * value == pytest.approx(
                a.s.p.M0 * a.s.p.energy(b)[0], rel=1e-8
            )
        assert a.trace(-0.2, x, b) == 0.0
    # The same source with decreasing m cannot supply the largest earlier gate in D0.
    assert 0.5 * exp(2 * atanh(0.5)) > 0.99


def test_covariance_and_detector():
    for x in a.s.RIMS:
        q = sqrt(1 - x * x)
        for t, u in ((0.003, -0.002), (0.012, 0.006)):
            v, w = 0.5 * exp(t), 0.5 * exp(u)
            m, n = v / (1 + x), w / (1 + x)
            cov = m * n / (4 * pi * pi * ((x * (m - n)) ** 2 - (m - n) ** 2))
            assert cov == pytest.approx(-v * w / (4 * pi * pi * q * q * (v - w) ** 2))
    for b in a.s.p.WIDTHS:
        for y in (-0.61, -0.1, 0.27):
            t = y * b
            d = 1e-6 * b
            f, g, h = a.profiles(t, b)
            diff = (a.profiles(t + d, b) - a.profiles(t - d, b)) / (2 * d)
            assert g == pytest.approx((t + 0.5) * diff[0], rel=1e-8)
            assert h == pytest.approx(diff[1], rel=1e-8)
            assert f == pytest.approx((t + 0.5) * a.s.p.odd(t, b))
