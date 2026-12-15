"""Recover volume and clock response from homogeneous test metrics."""

from fractions import Fraction as F
import json
from math import log, pi
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import diamond_response as d


def volume_and_clock(x, y, shift):
    def gain(m):
        return m + shift(m)

    time = quad(lambda m: 1 / gain(m), x, y)[0]
    volume = (
        4
        * pi
        / 3
        * quad(
            lambda m: min(m - x, y - m) ** 3 / gain(m) ** 4, x, y, points=[(x + y) / 2]
        )[0]
    )
    return time, volume


@pytest.mark.parametrize("a", d.source.CAPS)
def test_adjust_the_later_tip_on_the_clock(a):
    cap = d.source.cap(a)
    x, y = cap["tips"]
    time, volume, slope = d.baseline(a)
    assert abs(log(y / x) - time) < 1e-14
    np.testing.assert_allclose(
        volume_and_clock(x, y, lambda m: 0), [time, volume], atol=1e-14, rtol=0
    )

    def at(t):
        # Both tips move. Match the proper duration without using dV/dτ.
        def trial(z):
            return volume_and_clock(
                x + 0.05 * t, z, lambda m: t * (pi * m**5 / 15 - 0.013)
            )

        new_y = brentq(lambda z: trial(z)[0] - time, y - 0.01, y + 0.01, xtol=1e-15)
        return trial(new_y)[1]

    eps = 0.0002
    value = (at(eps) - at(-eps)) / (2 * eps)
    expected = cap["flat_stress"] * a * a / 3
    assert abs(value - expected) < 1e-10
    dt, dv, matched = d.direct(x, y, lambda m: pi * m**5 / 15)
    assert dv < 0 < matched
    assert abs(slope * dt + expected - dv) < 1e-14
    assert abs(d.direct(x, y, lambda m: 1)[2]) < 1e-12
    assert d.direct(x, y, lambda m: 0)[2] == 0
    assert abs(d.direct(x, y, lambda m: m)[2] - (slope * time - 4 * volume)) < 1e-13


def binomial(p, k):
    b = F(1)
    for i in range(k):
        b *= F(p - i, i + 1)
    return b


def term(p, k):
    return F(2, 2 * k + 1) * (
        binomial(p - 2, 2 * k)
        - F(24, (2 * k + 2) * (2 * k + 3) * (2 * k + 4)) * binomial(p - 5, 2 * k)
    )


def test_finite_cap_removes_short_duration_ambiguity():
    for p in (0, 1, 2, F(7, 2), 5):
        assert term(p, 0) == 0 and term(p, 1) == F(2, 15) * p * (2 * p - 7)
    p = F(7, 2)
    assert term(p, 2) == -F(39, 640)
    for k in range(2, 31):
        assert term(5, k) == term(0, k) == 0
        assert term(p, k) < 0
    for a in d.source.CAPS:
        x, y = d.source.cap(a)["tips"]
        M = (x + y) / 2
        series = sum(float(term(p, k)) * a ** (2 * k + 4) for k in range(2, 31))
        observed = d.direct(x, y, lambda m: m**3.5)[2]
        assert abs(observed - 4 * pi * M**2.5 * series / 3) < 1e-14
        assert observed < -13 * pi * M**2.5 * a**8 / 160


def test_finite_intervals_miss_a_local_response():
    # A compact polynomial with its first three derivatives zero at either end.
    # The support lies strictly in the left half of every tested interval.
    from numpy.polynomial import Polynomial

    z = Polynomial([0.0, 1.0])
    bump = ((1 - z * z) ** 8).deriv(4)
    left, right = 0.48, 0.51

    def profile(m):
        return m**5 * bump((m - 0.495) / 0.015)

    assert abs(profile(0.5)) > 1
    for a in d.source.CAPS:
        x, y = d.source.cap(a)["tips"]
        assert x < left < 0.5 < right < (x + y) / 2
        dt = quad(lambda m: profile(m) / m**2, left, right)[0]
        dv = quad(lambda m: (m - x) ** 3 * profile(m) / m**5, left, right)[0]
        assert max(abs(dt), abs(dv)) < 1e-10


def test_saved_predictions():
    actual = d.report()
    data = json.loads(d.OUT.read_bytes())
    assert actual["current_ball_sha256"] == data["current_ball_sha256"]
    assert data["eta"] is None and data["calibrated_v4_volume_response"] is None
    for label, row in actual["caps"].items():
        stored = data["caps"][label]
        for k, x in row.items():
            if k != "offset_control":
                assert abs(stored[k] - x) < 1e-13
        p = row["offset_control"]
        assert (
            abs(
                p["held_difference"] / p["calibration_difference"]
                - p["predicted_ratio"]
            )
            < 1e-8
        )
        assert (
            abs(p["predicted_ratio"] - stored["offset_control"]["predicted_ratio"])
            < 1e-10
        )
    with pytest.raises(ValueError):
        d.baseline(1.0)
    with pytest.raises(ValueError):
        d.direct(0.5, 0.4, lambda m: 1)
