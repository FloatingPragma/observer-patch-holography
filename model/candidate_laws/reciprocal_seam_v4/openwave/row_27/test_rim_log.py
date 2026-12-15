"""Independent angular-time inversion, endpoint control and source-blind test."""

import json
from math import exp, log, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import exp1

from ...runner import check
from . import rim_log as r


def test_chords_and_held_respondent():
    raw = r.report()
    check(raw, json.loads(r.OUT.read_bytes()))
    assert abs(raw["uniform_half"] - 3 / 16) < 1e-14
    assert abs(raw["inferred_q"] - 3 / 5) < 1e-14
    u = raw["uniform_half"]
    for q in [0.999, 0.6, 0.1, 0.001]:
        k = sqrt(1 - q * q) / q
        # Independent hyperbolic cosine rule in the optical metric.
        for s in [0, u, 0.5, 0.92, 1]:
            t = np.arccosh(1 + 2 * k * k * s) / np.arccosh(1 + 2 * k * k)
            assert abs(t - r.delay(s, q)) < 2e-13
            assert abs(r.invert(t, q) - s) < 2e-13
    assert 2.5e-6 < raw["changed_right_angle"] - raw["right_angle"] < 2.6e-6
    s = np.linspace(0, 1, 1025)

    def warp(z):
        return z + r.STEP * z * (1 - z) * (z - u) ** 2

    np.testing.assert_allclose(warp(np.array([0, u, 1])), [0, u, 1], atol=1e-14, rtol=0)
    # Relative ranks of a source and the same uniform reference always pass.
    assert np.all(np.diff(warp(s)) > 0)
    assert abs(r.invert(raw["changed_right_angle"], r.Q) - 0.5) > 4e-6


def test_exact_contrasts_and_clipping():
    raw = r.report()
    np.testing.assert_allclose(raw["shift"], np.log([2, 3]) / 6000, rtol=0, atol=1e-16)
    # X=-ln(s) is exponential. Integrate the omitted tails in that variable.
    capped = []
    for d in range(1, 5):
        loss = quad(lambda z: -np.expm1(-d * r.FLOOR * exp(-z)), 0, 50, epsabs=1e-15)[0]
        gain = exp1(d * r.CEILING)
        capped.append(log(d) - loss + gain)
        assert abs(loss - gain) < 4.1e-6
    np.testing.assert_allclose(
        np.array(capped) - capped[0],
        raw["uniform_subtracted_clipped"],
        rtol=0,
        atol=2e-11,
    )
    assert max(abs(np.subtract(raw["shift"], raw["clipped_shift"]))) < 3e-10
    assert 4 * 1e-7 * log(r.CEILING / r.FLOOR) + 4.1e-6 < 1.1e-5
    # In the aligned twelve-axis comparison a positive endpoint mass saturates.
    s = np.array([0, (1 - 1 / sqrt(5)) / 2, (1 + 1 / sqrt(5)) / 2, 1])
    p = np.array([1, 5, 5, 1]) / 12
    assert abs((p * (2 * s - 1)) @ list(map(r.score, s)) - log(2)) > 0.5


def test_direct_log_deficit():
    # Integrate by parts against CDF difference s-s^d, then put s=x².
    for row in r.report()["raw_deficit"]:
        q = row["q"]
        a = q * q / (1 - q * q)

        def integrand(x, d):
            h = sqrt(x * x + a)
            delta = (1 - x) * (1 + (1 + x) / (sqrt(1 + a) + h)) / (x + h)
            return (x * x - x ** (2 * d)) / (h * np.log1p(delta))

        for d, measured in enumerate(row["means"], 1):
            direct = quad(integrand, 0, 1, args=(d,), epsabs=1e-12, epsrel=1e-12)[0]
            assert abs(direct - measured) < 1e-10
            assert abs(direct - log(d)) <= row["bound"]
    assert r.deficit(0.001)["bound"] < 7.41e-6
    assert abs(r.deficit(0.6)["means"][1] - log(2)) > 0.065
