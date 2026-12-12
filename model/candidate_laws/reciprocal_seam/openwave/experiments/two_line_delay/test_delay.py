"""The calibration, the receiver margins and experiments that can fail."""

import unittest
from copy import deepcopy
from fractions import Fraction as F
import json

from . import check, read


class TwoLines(unittest.TestCase):
    def setUp(self):
        self.p = json.loads((read.HERE / "records.json").read_bytes())
        self.c = json.loads((read.HERE / "controls.json").read_bytes())
        self.f = [k["fringes"] for k in self.p["cases"]]

    def test_all_spacings_and_law(self):
        r = read.main()
        self.assertLess(r["clock"]["maximum_h_squared_width"], 1.67e-11)
        self.assertLess(r["clock"]["third_loss_error"], 4.28e-11)
        self.assertLess(r["phase"]["maximum_error_rad"], 2.01e-11)
        self.assertEqual(r["phase"]["measurements"], 32)
        self.assertEqual(r["timing"]["receiver_marks"][-1][-1], None)
        self.assertEqual(
            (r["clock"]["schedules"], r["change"]["schedules"]), (256, 256)
        )
        self.assertEqual(r["clock"]["single_aliases"], [21, 26])

    def test_independent_check_and_sensitivity(self):
        self.assertEqual(len(check.verify()[49]), 5)
        rims = check.charts(self.p, self.c)
        self.c["runs"][3]["records"][7][1] = "1/100000"
        with self.assertRaises(AssertionError):
            check.pulses(self.p, self.c, rims, F(1, 9))
        self.p["cases"][0]["route"].pop()
        with self.assertRaises(AssertionError):
            check.charts(self.p, self.c)

    def test_clock_change_and_holdout(self):
        a, b = self.f
        for t in (1, 3, 4):
            [(s, u, lo, hi)] = read.solve(read.sample(a, 2, 1), read.sample(b, t, 0))
            self.assertEqual((s, u), (2, t))
            self.assertTrue(lo <= F(1, 9) <= hi)
        self.assertFalse(
            read.solve(
                read.sample(a, 1, 0), read.sample(self.c["probes"][1]["changed"], 1, 0)
            )
        )
        a[2][0] *= 1.0001
        with self.assertRaises(AssertionError):
            read.clock_summary(self.f, F(1, 9))
        with self.assertRaises(ValueError):
            read.boxes(6, 0, 0)
        with self.assertRaises(ValueError):
            read.boxes(7, 1, 1)

    def test_gain_reading(self):
        import cmath

        banks = [deepcopy(k["blanks"]) for k in self.c["probes"]]
        # Change only the writer's phase. Keep the same fringe size.
        p = banks[1][0][1][1]
        z = complex(2 * p[0] - 1, p[2] - p[1]) * cmath.exp(0.05j * 28 / 6)
        p[:] = [(1 + z.real) / 2, (1 - z.imag) / 2, (1 + z.imag) / 2]
        with self.assertRaises(AssertionError):
            read.phases(banks, self.f, F(1, 9))


if __name__ == "__main__":
    unittest.main()
