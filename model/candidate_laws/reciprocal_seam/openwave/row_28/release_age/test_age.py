"""Checks from ordinary clock angles and inverse times, independent of interval code."""

import unittest
from math import atan2, exp, expm1, tanh
import json
import numpy as np
from scipy.optimize import brentq
from . import measure as m


class AgeTest(unittest.TestCase):
    def test_saved(self):
        self.assertEqual(m.run(), json.loads((m.HERE / "readings.json").read_text()))

    def test_amplitude(self):
        # Independent Rindler null legs from x^2-t^2=1 and the inertial line x=1.
        for u in (0.01, 0.21, 0.51):
            v = -np.log(2 - exp(u))
            self.assertAlmostEqual(1 / tanh(u / 2) - 1 / tanh(v / 2), 2, places=10)

    def test_age(self):
        r = json.loads(m.clock.SOURCE.read_bytes())["runs"]["level202-r3000"]
        hand = (
            np.unwrap(
                [atan2(y - 2**23 / 6, x - 2**23 / 6) for x, y in r["hand_clicks"][1]]
            )
            / 2
        )
        marks = r["routes"][0]["challenges"]
        a, b = hand[marks[0][::2]]
        c, d = hand[marks[-1][::2]]
        err = 0.005677 / 2
        start = a - err

        def gap(t):
            age = t - start
            return (1 / (age + a + err) - 1 / (age + b - err)) - (
                1 / (age + c - err) - 1 / (age + d + err)
            )

        self.assertGreater(gap(20), 0)
        self.assertTrue(9063 < brentq(gap, 100, 100000) < 9064)

    def test_counterexamples(self):
        # Solve directly at a fixed midpoint, separately from the interval certificate.
        for k in (3.610606325e-9, 5e-5):

            def estimate(time, x):
                return 1 / expm1(k * (time - x)) - 1 / expm1(k * (time + x))

            fraction = estimate(20026, 0.724) if k > 1e-8 else 1.0
            r = json.loads(m.clock.SOURCE.read_bytes())["runs"]["level202-r3000"]
            t = (
                np.unwrap(
                    [
                        atan2(y - 2**23 / 6, x - 2**23 / 6)
                        for x, y in r["hand_clicks"][1]
                    ]
                )
                / 2
            )
            for i, _, j in r["routes"][0]["challenges"]:
                mid = 20000 + (t[i] + t[j]) / 2
                pred = brentq(lambda x: estimate(mid, x) - fraction, 0, 1)
                self.assertLess(abs(pred - (t[j] - t[i]) / 2), 0.005677 / 2 - 0.0001)
