"""Counting, simultaneous energy calibration and coherent mode control."""

import json
from math import pi

import numpy as np
import pytest

from . import area_noise as a


def test_two_clipped_channels():
    # Explicit probability derivatives, including the common overflow symbols.
    _, means, ss, gg, stops = a.ball.mode_data(4)
    total = 0.0
    for n, s, g, stop in zip(means, ss, gg, stops, strict=True):
        k = np.arange(int(stop))
        q = n / (1 + n)
        p = q**k / (1 + n)
        dp = p * (k - n) / (n * (1 + n))
        p = np.r_[p, q**stop]
        dp = np.r_[dp, stop * q ** (stop - 1) / (1 + n) ** 2]
        ref = p[:, None] * p[None, :]
        tangent = s * dp[:, None] * p[None, :] + g * p[:, None] * dp[None, :]
        score = tangent / ref
        info = np.sum(ref * score**2)
        assert np.sum(tangent) == pytest.approx(0, abs=1e-12)
        assert np.sum(tangent * score) == pytest.approx(info)
        z = np.sin(
            k.sum() + np.arange(len(p))[:, None] + np.arange(len(p))[None, :] ** 2
        )
        centered = z - np.sum(ref * z)
        assert np.sum(tangent * z) ** 2 <= info * np.sum(ref * centered**2) + 1e-15
        total += info
    assert total == pytest.approx(a.information(4)["clipped_information"], rel=1e-13)


def test_asymptotic_and_receipt():
    data = a.report()
    saved = json.loads(a.OUT.read_bytes())
    assert data["source_sha256"] == saved["source_sha256"]
    # Integrate with d=1 analytically, then subtract the missing dyadic weights.
    exact = 16 * pi**3 / 9 * (52 / 21 - 16 / 15 + 4 / 3)
    z, w = np.polynomial.legendre.leggauss(20)
    for i in range(1, 51):
        low = 2.0**-i
        x = low * (1.5 + 0.5 * z)
        y = (8 * pi * pi * x / np.sinh(pi * x)) ** 2 * (26 * x**4 - 8 * x * x + 2) / 9
        exact -= (1 - low) * 0.5 * low * (w @ y)
    assert data["limiting_rescaled_information"] == pytest.approx(exact, abs=2e-11)
    err = 2.0
    for j, panel in data["levels"].items():
        assert panel == pytest.approx(saved["levels"][j], rel=1e-11)
        assert panel["clipped_information"] <= panel["unclipped_information"]
        delta = abs(panel["rescaled_information"] - exact)
        assert delta < err
        err = delta
        assert panel["regional_sd_needed"] * panel["gain_per_unit_sd"] == pytest.approx(
            a.ball.LIMIT
        )
    assert err < 0.002


def test_broad_mode_before_and_after():
    # Directly combine nested bins as amplitude vectors before squaring.
    for j in (4, 6):
        edges = a.ball.partitions(j)
        keep = (edges[:-1] >= 0.25) & (edges[1:] <= 1)
        mass, n, _, g, _ = a.ball.mode_data(j)
        v = np.sqrt(mass[keep] / mass[keep].sum())
        p = 1 / (1 + v**2 @ n[keep])
        slope = -((p * (v @ np.sqrt(g[keep]))) ** 2)
        info = slope**2 / (p * (1 - p))
        assert info > a.information(j)["unclipped_information"]
        for arm in json.loads(a.OUT.read_bytes())["broad_controls"]:
            assert arm["zero_slope"] == pytest.approx(slope, abs=1e-12)
            assert arm["information"] == pytest.approx(info, abs=1e-11)
        # Phase reversal before recombination can erase a signal that
        # individual number distributions cannot track.
        flipped = v * np.where(edges[:-1][keep] < 0.5, 1, -1)
        assert flipped**2 @ n[keep] == pytest.approx(v**2 @ n[keep])
        assert (flipped @ np.sqrt(g[keep])) ** 2 < (v @ np.sqrt(g[keep])) ** 2 / 2
