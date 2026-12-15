"""Check the entire survey against released probes and enclose the window choice."""

import json
from fractions import Fraction as F
from math import isqrt, pi

from flint import arb
import numpy as np
import pytest

from . import moving_pulse
from . import paired_surveys as s


def test_hidden_time_offsets_and_poles():
    def offset(b, t, x):
        return np.sin(137 * t) + b * b * 1024

    for band in s.shell.BANDS:
        records = s.stencil(band, 0.15, 32)
        assert s.observe(records, offset) == pytest.approx(0, abs=1e-12)
        assert (
            abs(s.observe(records[:2], s.entropy) - s.observe(records, s.entropy))
            > 0.01
        )


def test_time_dependent_pull_from_only_whole_surveys():
    # A smooth radial dilation with time-dependent lapse. Integrate the spatial
    # lengths separately at rest and use the raw moving metric survey.
    def p(t, x):
        return -np.sqrt(1 - x * x) * (1 + 2 * t) * x * x

    def n(t, x):
        return np.cos(t + 2 * x) + 2 * t * t

    def release(t, x):
        return x * x * (-2 * (1 - x * x) * np.sin(t + 2 * x) - 2 * x * p(t, x))

    def reading(b, t, r):
        if b == 0:
            return 4 * pi / 5 * (1 + 2 * t) * r**5 + np.sin(t)
        return np.array(
            [s.shell.measured((0.18, x), b, p, n, tau=t, order=18) for x in r]
        )

    for i, band in enumerate(s.shell.BANDS):
        slope = s.matched_slope() if i else 0
        for b in (-0.2, s.TILT):
            observed = s.observe(s.stencil(band, slope, 24, b), reading)

            def direct(t, x):
                # Invert x = r sqrt(1+b²w²), tanh(t−τ) = brw/sqrt(1-r²).
                y = np.tanh(t - s.EPOCH) ** 2
                r = np.sqrt((x * x - y) / (1 - y))
                return s.profile(r, band, slope)[0] * release(t, x)

            want = s.shell.weighted(band, b, direct, tau=s.EPOCH)
            assert observed == pytest.approx(want, abs=2e-14, rel=0)
            assert observed < 0


def test_same_source_held_release_and_wrong_lapse():
    saved = json.loads(s.OUT.read_bytes())
    assert s.report()["moving_shell_sha256"] == saved["moving_shell_sha256"]
    slope = s.matched_slope()
    assert slope == pytest.approx(-0.05922290, abs=1e-8)
    ns = [s.compare(i, order=52) for i in (0, 1)]
    for i, d in enumerate(ns):
        k = d["weight"]
        assert (
            d["slower_control"]["error_gain"]
            > 3 * d["paired_balance_error_gain_estimate"]
        )
        assert d["unit_mass_survey"] == pytest.approx(k, rel=1e-10)
        assert d["wide"]["eta_contrast"] == pytest.approx(
            saved["comparisons"][i]["wide"]["eta_contrast"], rel=1e-10
        )
        assert d["narrow"]["eta_contrast"] == pytest.approx(
            2 * d["wide"]["eta_contrast"], rel=1e-10
        )
        k, j = s.moments(s.shell.BANDS[i], i * slope)
        assert 2 * j - k < 0
    assert ns[0]["wide"]["eta_mean_inward"] == pytest.approx(
        4 * ns[1]["wide"]["eta_mean_inward"], rel=1e-10
    )
    with pytest.raises(ValueError):
        s.profile(0.23, s.shell.BANDS[0], 1.1)


def bounds(scale, slope, count=64):
    # Use reflection in w. Integrate f and (1-w^2) exactly on each tile.
    unit = 10**8

    def primitive(z):
        return z - 2 * z**3 / 3 + z**5 / 5 + slope * (z * z / 2 - z**4 / 2 + z**6 / 6)

    mlo, mhi, rlo, rhi = 0, 0, 0, 0

    def kernel(r, s2, other):
        # w endpoints may be chosen separately in the two positive factors.
        d = (r * unit) ** 2 / ((1 - r * r) * s2**3 * (1 - r * r * other) ** 2)
        return isqrt(d.numerator // d.denominator)

    for i in range(count):
        left = F(2 * i - count, count)
        right = F(2 * i + 2 - count, count)
        a, b = (scale * (11 + y) / 50 for y in (left, right))
        for j in range(count):
            u, v = F(j, count), F(j + 1, count)
            delta = (primitive(right) - primitive(left)) * (v - u - (v**3 - u**3) / 3)
            low, h = 1 + (3 * u / 8) ** 2, 1 + (3 * v / 8) ** 2
            lo = delta * kernel(a, h, low)
            hi = delta * (1 + kernel(b, low, h))
            mlo += lo
            mhi += hi
            rlo += lo * a * a * low
            rhi += hi * b * b * h
    return rlo / mhi, rhi / mlo


def test_matching_proved():
    a, b = bounds(1, 0)
    _, d = bounds(2, -1)
    e, _ = bounds(2, 1)
    assert d < 4 * a <= 4 * b < e


def test_apertures_with_same_epoch_reference():
    # Monotonic endpoints on [.20,.48]. All intermediate resting centres
    # occur on the tilted shell. See paired_surveys.md for the polar limits.
    b = arb("0.375")
    g = (1 + b * b).sqrt()
    a = arb("0.20")
    v = arb("0.48")
    epoch = arb("-0.1")
    m = epoch.exp() / 2
    q = (1 - v * v).sqrt()
    assert m * (q - b * v) / (1 + g * v) > arb(".208")
    assert m * (q + b * v) / (1 - g * v) < arb(".982")
    assert m * ((1 - a * a).sqrt() + b * a) / (1 + g * a) < arb(".394")
    assert m * ((1 - a * a).sqrt() - b * a) / (1 - g * a) > arb(".5205")
    assert (b * v / q).atanh() < arb(".209")
    assert (g * q + b) / (1 - g * g * v * v).sqrt() < arb("1.55")
    for time in (arb("-.309"), arb(".109")):
        for sign in (-1, 1):
            end = (time + sign * arb(".40").atanh()).exp() / 2
            assert arb(".01") < end < arb(".99")
            assert sign * (end - arb(".5")) > arb(".03")
    for radius in (0.2, 0.24, 0.40, 0.48):
        for width in s.shell.pulse.WIDTHS:
            args = width, radius, s.EPOCH, s.TILT
            assert moving_pulse.waist(*args, order=144) == pytest.approx(
                moving_pulse.forecast(*args), abs=2e-10, rel=0
            )
