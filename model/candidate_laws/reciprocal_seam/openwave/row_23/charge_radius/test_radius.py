"""Can a different radius, reference or coupling pass on these meters?"""

from fractions import Fraction as F
import json
import unittest

from . import read


class RadiusTest(unittest.TestCase):
    def setUp(self):
        self.positions, self.work = read.records()

    def test_held_rates(self):
        result = read.decode(self.positions, self.work)
        expected = json.loads((read.HERE / "comparison.json").read_bytes())
        self.assertEqual(result, expected)
        first, other = result["results"][:2]
        self.assertLess(other["onset"][1], 1.015)
        self.assertGreater(first["onset"][0], 1.015)
        self.assertEqual(
            result["pooled_onset_rejected"],
            [["original", 1, 1.029], ["low", 1, 1.15]],
        )

    def test_parity_selects_root(self):
        # Interchanging the two solutions preserves all pooled charge
        # statistics. Only one is admissible on a high odd reading.
        a, b = F(1, 4), F(4)
        x, y = [1 / (1 + d**2) for d in (a, b)]
        self.assertEqual(a * x, b * y)
        self.assertNotEqual(x, y)
        self.assertTrue((1 + x) / 2 > F(3, 4) > (1 + y) / 2)
        self.positions["trials"][0][3] = read.UNIT // 2
        with self.assertRaises(AssertionError):
            read.forecast(self.positions)

    def test_no_motion(self):
        self.positions["trials"][0][4:6] = [read.UNIT // 2] * 2
        with self.assertRaises(AssertionError):
            read.forecast(self.positions)

    def test_displacement_witness(self):
        self.positions["trials"][0][2] = read.UNIT // 2
        with self.assertRaises(AssertionError):
            read.forecast(self.positions)

    def test_timing_reassignment(self):
        banks = self.work["banks"]
        banks[0]["rate"], banks[1]["rate"] = banks[1]["rate"], banks[0]["rate"]
        with self.assertRaises(AssertionError):
            read.decode(self.positions, self.work)

    def test_constant_response(self):
        rows = self.work["banks"][0]["comparisons"]
        price = {(h, d): costs for h, s, d, *costs in rows if s == 0}
        for row in rows:
            row[3:] = price[row[0], row[2]]
        with self.assertRaises(AssertionError):
            read.decode(self.positions, self.work)

    def test_mistaken_static_reference(self):
        for row in self.work["banks"][0]["comparisons"]:
            if row[1] == 0:
                row[3] += 10**5
                row[4] += 10**5
        with self.assertRaises(AssertionError):
            read.decode(self.positions, self.work)

    def test_changed_probe_duration(self):
        self.work["pulse_counters"][0][1][4][3] *= 2
        with self.assertRaises(AssertionError):
            read.decode(self.positions, self.work)

    def test_direct_price(self):
        self.work["banks"][0]["comparisons"][4][4] += 1000
        with self.assertRaises(AssertionError):
            read.decode(self.positions, self.work)


if __name__ == "__main__":
    unittest.main()
