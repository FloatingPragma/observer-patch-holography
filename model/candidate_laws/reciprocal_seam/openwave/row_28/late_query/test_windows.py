"""Test exact window reconstruction, hidden alternatives and proper-clock scaling."""

from decimal import Decimal as D
from fractions import Fraction as Q
import json
import math
import unittest

from . import window as w


class Windows(unittest.TestCase):
    def test_receipt(self):
        self.assertEqual(w.report(), json.loads((w.HERE / "windows.json").read_text()))

    def test_independent_integration(self):
        # X(t) = 1024 ln(2) (2^t + 2^(-t) - 2); integrate from t=j+1 to j+2.
        for j, value in enumerate(w.examples()["dust_vacuum"]):

            def primitive(t):
                return 1024 * (2**t - 2 ** (-t) - 2 * t * math.log(2))

            weight = primitive(j + 2) - primitive(j + 1) + 2048 * math.log(2) + 17
            self.assertAlmostEqual(weight, value, places=8)

    def test_gain_offset_and_rate(self):
        for data in w.examples().values():
            k, fifth = w.infer(data[:4])
            shifted = [Q(3, 7) * v + 31 for v in data]
            self.assertEqual(w.infer(shifted[:4]), (k, shifted[4]))
            self.assertEqual(fifth, data[4])
            self.assertNotEqual(fifth, data[4] + 1)
        self.assertAlmostEqual(float(w.rate(Q(5, 4), 2)), math.log(2) / 6)
        self.assertEqual(w.rate(1, 7), 0)

    def test_other_scale_and_clock(self):
        # q=3, both signs of the exponent. Stretching all clocks halves h.
        data = [3 ** (j + 6) + 3 ** (4 - j) + 19 for j in range(5)]
        k, fifth = w.infer(data[:4])
        self.assertEqual((k, fifth), (Q(5, 3), data[4]))
        self.assertAlmostEqual(float(w.rate(k, 1)), math.log(3) / 3)
        self.assertAlmostEqual(float(w.rate(k, 2)), math.log(3) / 6)

    def test_rejections(self):
        for data in (
            [0, 0, 0, 0],
            [1, 2, 3, 4],
            [8, 4, 2, 1],
            [0, 1, 4, 8],
            [1, 2, 4, 10],
        ):
            with self.assertRaises(ValueError):
                w.infer(data)
        with self.assertRaises(ValueError):
            w.rate(Q(5, 4), 0)

    def test_resolution(self):
        for ticks in (7904, 1580):
            r = w.sensitivity(ticks)
            x = D(r["three_h_delta"])
            self.assertLess(
                abs(2 * D(r["recurrence_k_minus_one"]) / x**2 - 1), D("1e-11")
            )
            self.assertLess(
                abs(x / D(r["duration_seconds"]) / D("5.3733e-18") - 1), D("1e-5")
            )


if __name__ == "__main__":
    unittest.main()
