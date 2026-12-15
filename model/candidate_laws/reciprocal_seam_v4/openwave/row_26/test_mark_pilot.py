"""Independent optical-gauge arrival times and native neutral returns."""

import json
from math import acos, atan2, atanh, cos, sin, sqrt, tanh

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import mark_pilot as m


def test_neutral_calibration():
    record = json.loads(m.OUT.read_bytes())
    for row in record["readings"]:
        trial = m.rates(row["omega"], row["sign"])
        for key, val in trial.items():
            np.testing.assert_allclose(val, row[key], rtol=1e-11, atol=3e-14)
        a, b = row["fringes"]
        k = atan2(5 * b - 1, 5 * a - 1)
        y = acos(sqrt((5 * sum(row["returns"]) - 1) / 2))
        v = 5 * np.diff(row["clicks"])[0]
        np.testing.assert_allclose(
            [cos(y), y, v, sqrt(2) * v * m.slowness(y)],
            [(1 + cos(k)) / 2, row["omega"], row["sign"] * sin(k) / (2 * sin(y)), 1],
            atol=3e-14,
            rtol=0,
        )


def test_independent_flights():
    # Solve for a moving areal endpoint at unchanged radar address.
    def run(t, r, omega):
        def f(y):
            return 1 - y * y - 2 * t / y

        def lapse(y):
            return m.Q * sqrt(f(y) / f(m.W))

        def times(y):
            return 1 / (lapse(y) * sqrt(f(y)))

        target = atanh(r) - atanh(m.W)
        R = brentq(
            lambda x: quad(times, m.W, x)[0] - target, r - 0.01, r + 0.01, xtol=1e-15
        )

        def crossing(y):
            z = omega * m.Q / lapse(y)
            pitch = acos(2 * cos(z) - 1)
            return times(y) * sqrt(2) * sin(z) / sin(pitch)

        elapsed = abs(target) + abs(quad(crossing, m.W, R)[0])
        return 1 - elapsed / m.GATE

    for row in json.loads(m.OUT.read_bytes())["forecasts"]:
        r, w = row["address"], row["omega"]
        t = 1e-6
        p = run(0, r, w)
        assert 0 < p < 1
        np.testing.assert_allclose(
            [p, (run(t, r, w) - run(-t, r, w)) / (2 * t)],
            [row["blank"], row["yes_slope_per_T"]],
            atol=3e-9,
            rtol=0,
        )
        for key, val in m.forecast(r, w).items():
            np.testing.assert_allclose(val, row[key], atol=2e-13, rtol=1e-11)


def test_remove_pitch_and_offset_and_hold_third_frequency():
    for x in np.linspace(-0.138, 0.155, 11):
        r = tanh(x + atanh(m.W))
        b = 2 * x
        pitch = 0.5 * x * x
        offset = 0.67 * x

        def measured(omega):
            y = omega * m.Q / sqrt(1 - r * r)

            def value(t):
                return np.mean(
                    [
                        (1 + t * pitch)
                        * m.slowness((y + t * sign * offset) / (1 + t * b))
                        for sign in (1, -1)
                    ]
                )

            t = 1e-5
            return m.sensitivity(y), (value(t) - value(-t)) / (2 * t * value(0.0))

        (s1, a), (s2, d), (s3, j) = map(measured, m.FREQ)
        assert s2 - s1 > 0.097
        estimate = (a - d) / (s2 - s1)
        np.testing.assert_allclose(
            [estimate, a + (s1 - s3) * estimate], [b, j], rtol=0, atol=5e-10
        )
        if x > 0.1:
            assert (
                abs(a - d) > 0.02
            )  # A single frequency can be matched by pitch drift alone.
    z = 0.62 * m.Q / sqrt(0.75)
    assert m.slowness(z) * (atanh(0.5) - atanh(m.W)) + atanh(0.5) - atanh(m.W) < 0.321
