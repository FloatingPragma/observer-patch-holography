"""Independent prices by enumerating the weak placements, and pointer controls."""

from fractions import Fraction as F
from itertools import product
import json
from math import atan2
import unittest

import numpy as np

from . import check as c


class Balance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = c.refresh()
        cls.old = json.loads(c.OUT.read_bytes())

    def test_enrollment_and_transfer(self):
        for k in self.old.keys() - {"readings"}:
            self.assertEqual(self.old[k], self.r[k])
        self.assertEqual(self.r["checked_words_by_sector"], [38880] * 2)
        self.assertEqual(
            self.r["pickup_per_hole_x1296"], np.diag([0, 1296, 1296]).tolist()
        )
        for k in ("N", "P"):
            for got, recorded in zip(self.r["readings"], self.old["readings"]):
                self.assertEqual(got[k]["gap_x1e18"], recorded[k]["gap_x1e18"])
                np.testing.assert_allclose(
                    got[k]["even_shells"], recorded[k]["even_shells"], atol=1e-9, rtol=0
                )

    def test_prices_from_weak_placements(self):
        for p in (0, 1):
            full, shift = c.average(p, 2)
            off, _ = c.average(p, 0)
            delta = full - off
            self.assertFalse(np.any(delta - np.diag(delta.diagonal())))
            self.assertEqual(shift, F(5, 36))
            for h, mid in product(range(10), range(3)):
                total = 0
                for places in product(range(3), repeat=3):
                    stocks = [1] * 9
                    for i, j in enumerate(places):
                        stocks[3 * i + j] = -3 * int((i == mid) == bool(p))
                    stocks.insert(h, 0)
                    self.assertEqual(sum(stocks), 3 * p)
                    for wt, b in zip(c.SLOTS, c.B[p]):
                        fields = np.cumsum(stocks) + b
                        total += wt * (int(fields @ fields) + 9 * p)
                k = 3 * h + mid
                self.assertEqual(F(total, 27 * 8 * 18), F(int(delta[k, k]), c.app.D))

    def test_wider_release_and_uncompensated_charge(self):
        for row in self.r["readings"]:
            self.assertLess(row["whole_x1e12"][1], 0)
            self.assertGreater(row["ring_x1e12"][0], 0)
            self.assertLess(row["ring_minus_quarter_x1e12"][1], 0)
            self.assertLess(
                row["ring_x1e12"][1], F(row["controls"]["wide_P_extra"]) * 10**12
            )
            self.assertNotEqual(F(row["controls"]["static_tilt"]), 0)
            self.assertGreater(row["pickup_probability"], 0.91)
            t = row["tagged"]
            self.assertGreater(t["early_2T"][0], t["late_2T"] + 0.015)
            self.assertGreater(t["late_2T"], 0.86)
            self.assertLess(t["at_zero"], 1e-5)
            self.assertGreater(t["early_tail_amplitude"], 0)

    def test_four_counters_at_each_exposure(self):
        for row, old in zip(self.r["readings"], self.old["readings"]):
            for k in ("whole_x1e12", "ring_x1e12", "leg_price"):
                self.assertEqual(row[k], old[k])
            a = row["ring_x1e12"][0] / 1e12
            d = float(F(row["leg_price"]))
            for i, j in ((1, 1), (2, 1), (1, 0), (0, 1)):
                key = f"ring{i}_leg{j}"
                part = row["counts"][key]
                self.assertLess(part["max_counter_error_16_256"][1], 5e-5)
                counts = part["counters_at_256"]
                np.testing.assert_allclose(
                    counts, old["counts"][key]["counters_at_256"], atol=1e-9, rtol=0
                )
                for t, (x, y, z, w) in enumerate(counts, 1):
                    self.assertAlmostEqual(x + y, z + w, 9)
                    self.assertGreater(x + y, 0.9)
                    self.assertLess(
                        abs(atan2(z - w, x - y) - t * (i * a - j * d)), 0.0002
                    )
                    # The two quadratures vanish when the detector keeps the arm.
                    blanks = c.banks(np.sqrt(x + y), np.sqrt(z + w), keep=False)
                    self.assertEqual(len(set(blanks)), 1)

    def test_finite_budget(self):
        for t, n in ((4, 2**37), (2 * c.STEP, 2**99)):
            self.assertLess(F(2 * (53 * t) ** 2, n), F(7, 10**7))


if __name__ == "__main__":
    unittest.main()
