"""Separate source, directional and variance controls."""

from fractions import Fraction as F
import json
import unittest

from . import check


class Masks(unittest.TestCase):
    def test_receipt(self):
        self.assertEqual(
            check.run(), json.loads((check.HERE / "record.json").read_bytes())
        )

    def test_cross_sign(self):
        events, device = check.read_data()
        d = events["records"]
        d["signed_circulations_in_billionths"][1][d["order"].index([0, 1])][0] *= -1
        with self.assertRaises(AssertionError):
            check.differences(events, device)

    def test_away_from_grid(self):
        for den in range(2, 24):
            for n in range(den + 1):
                p = F(n, den)
                self.assertEqual(F(check.mask(p)), p - p * p)

    def test_mean_only(self):
        u = F(1, 7)
        gap = -F(8, 15)
        self.assertEqual(check.excess(u, gap), F(128, 3675))
        self.assertEqual(check.excess(u, 0), 0)
        self.assertNotEqual(check.excess(u, gap), check.excess(u, u * gap))


if __name__ == "__main__":
    unittest.main()
