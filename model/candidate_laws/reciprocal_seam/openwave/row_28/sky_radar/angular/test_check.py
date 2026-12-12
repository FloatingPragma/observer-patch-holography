"""Cross-check the archived angles, geometric bound, tail and flat alternative."""

import itertools
import json
from math import asin, atan2, cos, exp, log, pi, remainder, sin, sinh, sqrt
import unittest

from .check import HERE, SOURCE, result
from ..units import comparison


class AngleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = json.loads(SOURCE.read_bytes())
        cls.data = result()

    def test_replay(self):
        self.assertEqual(self.data, json.loads((HERE / "readings.json").read_bytes()))
        self.assertEqual(self.data["pairs"], 390)
        trials = self.raw["clock_trials_per_quadrature"]
        critical = asin(sqrt(24 * log(780 / 0.01) / trials))
        self.assertLess(0.005676, critical)
        self.assertLess(critical, 0.005677)
        self.assertLess(float(self.data["angular_failure_upper"]), 0.01)
        self.assertLess(float(self.data["marginal_failure_upper"]), 0.01)
        with self.assertRaises(ValueError):
            result(SOURCE.read_bytes() + b" ")

    def test_geometry(self):
        # Independent binary64 check of the two angular half planes.
        for k in range(40):
            t = pi * k / 20
            a, b = cos(t), sin(t)
            d = 0.005677
            for error in (0, 0.005, -0.007, 0.1, -1.1, 2.9, pi):
                u, v = cos(t + error), sin(t + error)
                outer = max(
                    sign * cos(d) * (v * a - u * b) - sin(d) * (a * u + b * v)
                    for sign in (-1, 1)
                )
                self.assertEqual(outer > 0, abs(error) > d)

    def test_timestamp_corners(self):
        # Obtain the angles from frequencies, compare all 64 endpoint vertices
        # at the binding triple and check the common-duration flat clock.
        level = "level202-r3000"
        raw = self.raw["runs"][level]
        n = self.raw["clock_trials_per_quadrature"]
        phase = []
        for c, s in raw["hand_clicks"][1]:
            angle = atan2(s / n - 1 / 6, c / n - 1 / 6)
            if phase:
                angle = phase[-1] + remainder(angle - phase[-1], 2 * pi)
            phase.append(angle)
        tags = next(x["challenges"] for x in raw["routes"] if x["slot"] == 0)
        row = self.data["levels"][level]["panels"][1]

        def largest(ids, h, pad):
            coords = [(phase[tags[i - 1][0]], phase[tags[i - 1][2]]) for i in ids]
            scores = []
            for signs in itertools.product([-1, 1], repeat=6):
                endpoints = [
                    (t + sgn * pad) / 2
                    for t, sgn in zip(itertools.chain(*coords), signs)
                ]
                a, b, c = [
                    h * (s + r) / 2 for s, r in zip(endpoints[::2], endpoints[1::2])
                ]
                x, y, z = [
                    sinh(h * (r - s) / 2)
                    for s, r in zip(endpoints[::2], endpoints[1::2])
                ]
                scores.append(
                    ((sinh(c - b) * x + sinh(b - a) * z) / (sinh(c - a) * y), signs)
                )
            return max(scores)

        for method, key in (
            ("angular", "raw_angular_pad"),
            ("marginal", "raw_marginal_pad"),
            ("previous", "previous_raw_pad"),
        ):
            pad = self.data[key]
            ids, h = row[method]["tags"], row[method]["exclude_from"]
            score, best = largest(ids, h, pad)
            self.assertEqual(best, (-1, 1, 1, -1, -1, 1))
            self.assertLess(score, float(row[method]["ratio_upper"]))
            self.assertLess(score, 1)
            self.assertGreater(largest(ids, h - 1e-6, pad)[0], 1)
            for s, _, r in tags:
                self.assertLess(abs((phase[r] - phase[s]) / 2 - 1.448), pad)
        co = row["comoving_angular"]
        self.assertEqual(co["tags"], [1, 7])
        self.assertEqual(co["exclude_from"], 0.000220195)
        # Compare launch and duration integrals directly on the extreme boxes.
        first, _, back = tags[0]
        last, _, end = tags[-1]
        allowance = self.data["raw_angular_pad"]
        duration0 = (phase[back] - phase[first]) / 2 - allowance
        duration1 = (phase[end] - phase[last]) / 2 + allowance
        gap = (phase[last] - phase[first]) / 2 - allowance
        for rate in [0.000220194, 0.000220195]:
            quotient = (
                exp(-rate * gap)
                * (1 - exp(-rate * duration1))
                / (1 - exp(-rate * duration0))
            )
            self.assertEqual(quotient < 1, rate == co["exclude_from"])
        self.assertEqual(row["angular"]["tags"], [1, 3, 7])
        self.assertLess(largest([1, 4, 7], 0.008538, 0.008272)[0], 1)
        self.assertGreater(largest([1, 4, 7], 0.008538, 0.008273)[0], 1)
        self.assertLess(780 * exp(-n * sin(0.008272) ** 2 / 24), 3.21e-8)

    def test_conversion(self):
        old = comparison()
        panel = self.data["levels"]["level202-r3000"]["panels"][1]
        edge = panel["angular"]["exclude_from"]
        self.assertEqual(edge, 0.007115)
        self.assertEqual(panel["marginal"]["exclude_from"], 0.008258)
        self.assertEqual(panel["previous"]["exclude_from"], old["free_excluded_from"])
        self.assertLess(edge, old["oblique_compatible_example"])
        direct = old["direct_angular_test"]
        self.assertTrue(direct["trial_excluded_on_both"])
        self.assertLess(direct["comoving_fractional_growth_upper"], 0.008321)
        self.assertGreater(direct["trial_comoving_fractional_growth_lower"], 0.3787)
        self.assertAlmostEqual(
            direct["screen_forecast_requires_years_per_radian_below_comoving"] / 1e6,
            3.895692,
            places=6,
        )
        tiny = direct["forecast_growth_upper_if_pulse_is_planck_time"]
        self.assertTrue(5.021e-60 < tiny < 5.023e-60)
        rate = old["conditional_screen_h_per_second"]
        self.assertAlmostEqual(edge / rate / 31557600 / 1e6, 125.878645, places=6)
        self.assertLess(
            old["conditional_screen_per_radian_if_pulse_is_planck_time"], 1.335e-61
        )
