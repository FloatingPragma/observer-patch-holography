"""Check the calibrated clock, the full instrument and equal-dose identifiability."""

from itertools import product
import json
from math import acosh, log
import unittest

import numpy as np

from . import acquire, read


class FreeScale(unittest.TestCase):
    def setUp(self):
        self.d = json.loads((read.HERE / "records.json").read_bytes())

    def test_reproduction(self):
        actual = json.loads(json.dumps(acquire.study(False)))
        self.assertEqual(actual, self.d)
        result = read.compare(actual)
        known = json.loads((read.HERE / "comparison.json").read_bytes())
        self.assertEqual(
            known.pop("records_sha256"), read.digest(read.HERE / "records.json")
        )
        self.assertEqual(result, known)

    def test_entire_return_on_short_histories(self):
        # Check both columns for every binary pulse/exchange history of length
        # five, including unbalanced final permutations. A reference tensors on.
        _, _, (_, swap, dwell, _, _) = acquire.setup(False)
        for steps in product(product([False, True], repeat=2), repeat=5):
            u = np.eye(2, dtype=complex)
            k = 0
            moved = False
            for exchange, visit in steps:
                if exchange:
                    moved = not moved
                    u = swap @ u
                u = dwell[int(visit), :, None] * u
                k += int(visit != moved)
            if moved:
                u = swap @ u
            expected = np.exp(-1j * np.array([25 - 3 * k, 10 + 3 * k]) / 108)
            np.testing.assert_allclose(u, np.diag(expected), rtol=0, atol=2e-14)

    def test_half_rates_and_controls(self):
        result = read.compare(self.d)
        idle, front, early, middle, late = result["comparisons"]
        self.assertIsNone(idle["half_per_record"])
        self.assertEqual(idle["distinct_single"], 1)
        self.assertEqual(idle["phase_separated"], idle["phase_adjacent"])
        for c in [front, early, middle, late]:
            self.assertEqual(c["unprobed"], front["unprobed"])
            self.assertEqual(c["distinct_single"], 2)
            self.assertEqual(c["phase_separated"], 0)
            self.assertGreater(abs(c["phase_adjacent"]), 0.1)
        self.assertAlmostEqual(front["half_per_record"], log(3) / 128, 9)
        self.assertAlmostEqual(late["half_per_record"], log(3) / 128, 9)
        self.assertAlmostEqual(middle["half_per_record"], acosh(2) / 64, 9)
        self.assertLess(middle["half_per_record"], result["free_radians_per_record"])
        self.assertGreater(early["half_per_record"], result["free_radians_per_record"])
        self.assertLess(early["normalized_response"][2], 0)
        self.assertGreater(early["normalized_response"][3], 0)

    def test_incorrect_blank_or_mark(self):
        for copy in [0, 1]:
            for q in [0, 1, 2]:
                observed = self.d["cases"][1]["prices"][0][copy]
                observed[q] += 10000
                with self.assertRaises(AssertionError):
                    read.compare(self.d)
                observed[q] -= 10000

    def test_trigger_and_age(self):
        c = self.d["cases"][2]
        c["exchanges"][0] += 1
        with self.assertRaises(AssertionError):
            read.compare(self.d)
        c["exchanges"][0] -= 1
        c["records"][32], c["records"][33] = c["records"][33], c["records"][32]
        with self.assertRaises(AssertionError):
            read.compare(self.d)

    def test_wrong_frequency(self):
        self.d["calibration"][1][1][2] -= 1000
        with self.assertRaises(AssertionError):
            read.compare(self.d)


if __name__ == "__main__":
    unittest.main()
