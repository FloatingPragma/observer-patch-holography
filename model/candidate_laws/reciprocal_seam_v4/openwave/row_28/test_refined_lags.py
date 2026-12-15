"""Endpoint checks against exact positive-lag coefficients and native sign returns."""

from fractions import Fraction as F
from math import comb
import json

import numpy as np
import pytest

from . import refined_lags as a

s = a.sr


def test_stencil_and_return_bound():
    half = [10103, -25440, -45212, 209760]
    taps = np.array([F(k, 737280) for k in [*half, 438858, *half[::-1]]])
    np.testing.assert_allclose(a.stencil(), taps.astype(float), rtol=0, atol=1e-15)
    q = np.convolve(taps, taps)
    d = np.arange(-8, 9)
    assert sum(q) == 1 and sum(abs(q)) < 1.34
    assert sum(q * d**2) == F(-5, 24) and sum(q * d**4) == F(251, 1920)
    for power in range(8):
        assert sum(q * d**power * (-1) ** (d + 8)) == 0

    def envelope(n):
        j = n // 2
        return F(comb(2 * j, j), 4**j) ** 2 / (2 * (2 * j + (2 if n % 2 else -1)))

    w = np.array([envelope(n) for n in range(769)])
    lo = F(3141592653589793, 10**15)
    for n in range(33, 761):
        amp = (q @ w[n + d]) * int(n) ** 2
        assert (
            1 - F(61, 10**8) < lo * amp < (lo + F(1, 10**15)) * amp < 1 + F(61, 10**8)
        )


def test_positive_angular_control():
    x = s.POLES
    weights = a.sky()
    assert 0.019 < min(weights) < max(weights) < 0.038
    for n in range(13):
        assert abs(weights @ x**n - (1 - n % 2) / (n + 1)) < 1e-13
    kernel = 0.75 / (1 - x / 2) ** 2
    assert 0.99953 < kernel.mean() < 0.99954
    assert abs(weights @ kernel - 1) < 3.6e-8


def test_replay_and_holds():
    tape = s.guide.tapes(s.guide.HORIZON)
    w = s.guide.ordered(tape)
    full = a.report(w)
    stored = json.loads(a.OUT.read_bytes())
    for f, data in full.pop("fields").items():
        for method in ("equally_weighted", "corrected"):
            actual = data[method]
            for key, value in actual.items():
                np.testing.assert_allclose(
                    stored["fields"][f][method][key], value, rtol=0, atol=1e-9
                )
            assert abs(actual["seventh_miss"]) < 0.000088
            assert abs(actual["held_odd"]) < 7e-8
            assert abs(actual["held_even"]) < 7e-7
        assert data["equally_weighted"]["finite_error"] > 0.26
        assert data["corrected"]["finite_error"] < 0.000068
        assert data["corrected"]["anchored_error"] < 0.000274
        assert abs(data["corrected"]["readings"][6] + 560) > 0.048
    stored.pop("fields")
    np.testing.assert_allclose(
        full.pop("angular_weights"), stored.pop("angular_weights"), rtol=0, atol=1e-14
    )
    assert full == stored
    rec = json.loads(s.OUT.read_bytes())["fields"]["0"]
    with pytest.raises(ValueError):
        a.samples(w[:768], np.array(rec["initial_comparisons"]))
    amp = abs(s.guide.read(tape)[25:769])
    assert amp[:, 0].max() < 0.116 and amp[:, 1].max() < 0.005


def test_sufficient_tolerance():
    # Maximum deviations on each sign probability and doubled odd rate.
    eps = 5e-13
    dg = 1e-9
    error = (0.116 * 4 * np.sqrt(2) + 0.005 * 4) * eps + 23 * eps**2
    assert error < 3.4e-13
    prior = json.loads(s.OUT.read_bytes())["fields"]
    for panel in prior.values():
        g = 2 * np.array(panel["initial_comparisons"])[:, 8]
        assert min(g) > 0.29 and g[0] > 0.4999 and g[0] * max(g) < 0.35
    raw = np.pi * s.N**2 * 1.34 * 0.351 * error + 561 * ((1 + dg / 0.29) ** 2 - 1)
    assert raw < 7.3e-6 and 0.000088 + 42 * raw < 0.0005
    assert 0.000274 + 1.001 * raw + 561 * ((1 - dg / 0.4999) ** (-2) - 1) < 0.0005
