"""Replay the short prefix. Independent radial quadrature checks both enclosures."""

import json
from math import sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import radar_range as rr

RAW = json.loads(rr.radar.OUT.read_bytes())["cases"]


def test_receipt_and_polarities():
    saved = json.loads(rr.OUT.read_bytes())
    assert saved == rr.report()
    assert rr.N == rr.PANELS == 32
    for name, bands in saved["intervals"].items():
        m = RAW[name]["inputs"][0]
        for lo, hi in bands:
            if m > 0:
                assert lo > 0
            elif m < 0:
                assert hi < 0
            else:
                assert lo < 0 < hi


@pytest.mark.parametrize("name", RAW)
def test_both_gaps(name):
    ticks = RAW[name]["delta_rho_ticks"][:64]
    p, widths, ranges, ep, es = rr.observe(ticks)
    bands = rr.residuals(ticks)
    m, l, h = RAW[name]["inputs"]
    energy2 = 1.6

    def lapse(r):
        return 1 - 2 * m / r - l * r**2 - 2 * h * r

    n = sqrt(lapse(1))

    def time(r):
        return quad(lambda b: n / (lapse(b) * sqrt(1 - lapse(b) / energy2)), 1, r)[0]

    radii = [
        1,
        *(brentq(lambda r, t=t: time(r) - t, 1, 3, xtol=1e-14) for t in (0.5, 1)),
    ]
    s = (np.asarray(radii) - 1) * n / energy2
    exact = [lapse(r) / energy2 for r in radii]
    q = np.polyfit(s, exact, 2)
    for true, estimated in zip(exact, p, strict=True):
        assert abs(true - float(estimated)) < float(ep)
    for i, (lo, hi) in enumerate(bands):
        assert abs(s[i + 1] - s[i] - float(widths[i])) < float(es)
        measured = quad(lambda b: n / lapse(b), radii[i], radii[i + 1])[0]
        assert abs(measured - float(ranges[i])) < 4 * float(rr.radar.TICK)
        predicted = quad(lambda x: 1 / np.polyval(q, x), s[i], s[i + 1])[0]
        signed = (-1) ** i * (predicted - measured)
        assert float(lo) < signed < float(hi)


def test_alternative_poles_fit_first_gap_only():
    # Point estimates treated as exact here. This is not an interval test for c.
    p, widths, obs, _, _ = rr.observe(RAW["compact"]["delta_rho_ticks"][:64])
    a, b = np.cumsum(np.asarray(widths, float))
    q = np.polyfit([0, a, b], np.asarray(p, float), 2)
    misses = []
    for offset in (0.05, 1.1):

        def distance(gain, left, right, offset=offset):
            def rate(s):
                return 1 / (
                    np.polyval(q, s) + gain * s * (s - a) * (s - b) / (s + offset)
                )

            return quad(rate, left, right)[0]

        scale = brentq(lambda g: distance(g, 0, a) - float(obs[0]), 0, 0.3)
        assert abs(distance(scale, 0, a) - float(obs[0])) < 1e-12
        # Check 0 < p < 1 throughout and A > 0 in the polynomial part.
        margin = abs(q[0]) * b * b + abs(q[1]) * b + scale * b * b
        assert margin < min(q[2], 1 - q[2])
        assert (
            np.polyval(q, -offset)
            + scale * (3 * offset**2 + 2 * (a + b) * offset + a * b)
            > 0
        )
        misses.append(distance(scale, a, b) - float(obs[1]))
    assert misses[0] < -81e-6 and misses[1] > 14e-6


def test_report_limits():
    ticks = RAW["opposite"]["delta_rho_ticks"]
    with pytest.raises(ValueError):
        rr.residuals(ticks)
    assert all(lo < 0 < hi for lo, hi in rr.residuals(ticks[:64], rr.F(1, 2**20)))
    with pytest.raises(ValueError, match="positive"):
        rr.quadratic_range([rr.F(1, 50)] * 3, [rr.F(1)] * 2, rr.F(1, 10), 0)
