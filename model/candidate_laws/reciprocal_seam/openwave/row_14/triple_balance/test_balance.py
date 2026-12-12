"""Cross checks of price selection, signed controls and spectroscopy."""

import json
import unittest
from fractions import Fraction as F
import numpy as np

from . import measure as m


class BalanceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((m.HERE / "readings.json").read_text())

    def test_integer_replay(self):
        self.assertEqual(self.data, m.acquire())

    def test_station_control(self):
        for p, expected in [(0, [0]), (1, [-2, -1])]:
            costs = {b: b * b + (b + 3 * p) ** 2 for b in range(-5, 6)}
            self.assertEqual(
                [b for b, c in costs.items() if c == min(costs.values())], expected
            )
        v = self.data["values"]
        self.assertTrue(any(row["free_b_middle"][0][1] < 0 for row in v))
        self.assertTrue(
            any(min(x[1] for x in row["both_b_gain_weight"]) < 0 for row in v)
        )

    def test_continuous_settings(self):
        for a, t, r in [
            (0.501, 0.985, 0.012),
            (0.63, 0.2, 0.9),
            (0.835, 0, 0.8),
            (1, 1, 1),
        ]:
            E, u = np.linalg.eigh(m.pencil(0, 0, a, t, r) / 18)
            self.assertGreater(u[1, 0] ** 2, 0.5)
            self.assertLess(max(u[0, 0] ** 2, u[2, 0] ** 2), 1 / 3)
            ep = min(
                np.linalg.eigvalsh(m.pencil(1, b, a, t, r) / 18)[0] for b in (-2, -1)
            )
            self.assertGreater(E[0] - ep, 0.08 / 18)
            for p, b in [(0, 0), (1, -1), (1, -2)]:
                out = m.filter_reading(p, b, a, t, r)
                self.assertGreater(out["success"], 0.12**2)

    def test_which_filter(self):
        f = self.data["filters"]["stopped"]
        self.assertEqual(f[0]["success"], 0.25)
        self.assertLess(f[0]["middle_unfiltered"], 0)
        self.assertGreater(f[0]["middle_selected"], 0.63)
        self.assertLess(f[1]["middle_selected"], 0)
        for a, t, sign in [(0, 0, 0), (0.25, 0.75, 0), (0.25, 1, -1), (0.25, 0.5, 1)]:
            u = np.linalg.eigh(m.pencil(0, 0, a, t, t))[1][:, 0]
            self.assertEqual(np.sign(round(float(u[1] ** 2 - 1 / 3), 10)), sign)

    def test_finite_budget(self):
        worst = max(
            F(x) for item in self.data["values"] for x in item["leakage_squared_upper"]
        )
        self.assertEqual(worst, F(1655, 972))
        error = 36 * np.pi / 10**12 + 1e-9
        self.assertLess(4 * error / 0.12, 1 / 3 - 0.705**2 / (1 + 0.705**2))
        self.assertLess(2 * np.arcsin((2 * error + 1e-12) / (0.12**2 / 900)), 0.08 / 18)
