"""Check the four appointments by independent spectra, exact rank and shifted clocks."""

from fractions import Fraction as Q
import json
from math import pi

import numpy as np
import pytest
from scipy.special import j1, roots_legendre

from . import wick_front as w


def test_minimal_within_menu_and_signed_gain():
    assert (w.A, w.B) == (-Q(6787, 28800), -Q(16973, 151200))
    assert w.DET == Q(186989, 2592000)
    assert (w.c(1, 3), w.c(2, 3)) == (Q(443, 960), -Q(29, 336))
    # Independent even columns and nonzero odd entries at each opposite pair.
    assert w.c(1) * w.c(2, 2) != w.c(2) * w.c(1, 2)
    assert all(w.WEIGHTS)
    for n in range(4):
        assert w.decode([w.c(i, n) for i in w.OFFSETS], 1, 1) == (0 if n < 3 else -1)


@pytest.mark.parametrize("r", [Q(13, 4), Q(4)])
@pytest.mark.parametrize("h", [Q(1, 8), Q(1, 16), Q(1, 32)])
def test_controlled_departures(r, h):
    assert r - 2 * h > 6 * h  # no overlap of the two six-box windows
    row = w.panel(r, h)
    assert w.decode(w.blank(r, h), r, h) == 0
    # Central difference of full translated kernels at fixed appointment times.
    step = h / 100000

    def timing(t):
        return w.decode(w.blank(r, h, t), r, h)

    slope = (timing(step) - timing(-step)) / (2 * step)
    assert abs(slope - 1) < Q(1, 10**9)
    assert row["delay_slope"] == 1

    # Changing the distance also changes all three blank coefficients.
    def flight(t):
        return w.decode(w.blank(r + t, h, t), r, h)

    assert abs((flight(step) - flight(-step)) / (2 * step) - 1) < Q(1, 10**9)

    # Width drift changes both the envelope and its scale at the fixed times.
    def wrong_width(e):
        return w.decode(
            [w.blank(r, h * (1 + e), i * h * e)[j] for j, i in enumerate(w.OFFSETS)],
            r,
            h,
        )

    slope = (wrong_width(step) - wrong_width(-step)) / (2 * step)
    predicted = -Q(3129755, 951944) * h * h / r
    assert abs(slope - predicted) < Q(1, 10**10)
    assert row["fractional_width_slope"] == pytest.approx(float(predicted))
    signs = np.sign([float(a) for a in w.WEIGHTS])
    assert w.decode(signs * 8 / pi, float(r), float(h)) == pytest.approx(
        row["unit_error_gain"]
    )


def test_independent_one_and_two_leg_spectra():
    stored = json.loads(w.OUT.read_text())
    for row, saved in zip(w.report()["panels"], stored["panels"], strict=True):
        r, h = row["range"], row["width"]
        for key in row:
            assert row[key] == pytest.approx(saved[key], abs=5e-12, rel=1e-12)
        # Fourier sine integral. The single transverse leg has density E J1(RE)/R.
        # The square has the second R² derivative of sin(RE)/R divided by two.
        x, dx = roots_legendre(20)
        half = 4 / r
        left = np.arange(0, 128 / h, 2 * half)
        energy = (left[:, None] + half * (x + 1)).ravel()
        times = r + h * np.array(w.OFFSETS)
        weight = np.tile(half * dx, len(left)) * np.sinc(energy * h / (2 * pi)) ** 12
        read = np.sin(np.outer(times, energy)) * weight
        z = energy * r
        coherent = read @ (4 * energy * j1(z) / r)
        blank = read @ (((3 - z * z) * np.sin(z) - 3 * z * np.cos(z)) / (4 * r**5))
        np.testing.assert_allclose(blank, row["blank"], rtol=0, atol=2e-10)
        np.testing.assert_allclose(
            coherent, row["coherent_samples"], rtol=0, atol=2e-10
        )
        assert -11 < row["scaled_delay"] < -7
