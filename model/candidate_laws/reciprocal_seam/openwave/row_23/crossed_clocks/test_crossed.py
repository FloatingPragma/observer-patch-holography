"""Exercise the identifiability, joint readout and sensitivity claims."""

from itertools import product
import json
import unittest
import numpy as np
from . import read


def data(file):
    return json.loads((read.HERE / file).read_bytes())


class TestCrossed(unittest.TestCase):
    def test_full_rank(self):
        read.verify_inverse()
        y = (-1) ** np.arange(read.T)
        for j in range(read.T):
            g = np.stack([np.eye(read.T)[j], np.eye(read.T)[-j - 1]])
            raw = np.array([read.cross(g, x, y) for x in read.H])
            np.testing.assert_array_equal(read.invert(raw), g)

    def test_held_and_optical(self):
        out = read.score(data("records.json"), data("../released_kernel/records.json"))
        self.assertLess(out["lag_error"], 2e-11)
        self.assertLess(out["held_error"], 1e-8)
        self.assertGreater(min(out["shift_error"], out["gain_error"]), 1e-4)
        self.assertLess(out["branch_bound"], 1.55)
        self.assertEqual(out["pt_negative"], 1)
        self.assertGreater(out["marked_pt_min"], 0.001)

    def test_three_signed_comparisons(self):
        # Keep the three measured coincidences as integers.
        row = next(p for p in data("records.json")["rows"] if p[:3] == [0, 1, 1])
        self.assertEqual(read.integer_witness(row[3]), -30205060909)
        self.assertEqual(read.integer_witness(row[4]), 981406972961)

    def test_contact(self):
        changed, taped = read.contact(data("contact.json"), data("records.json"))
        self.assertGreater(changed["max_held"], 9e-4)
        self.assertLess(taped["max_held"], 1e-8)
        self.assertGreater(changed["max_modulus_difference"], 1e-5)

    def test_lag_alias(self):
        # Leave the first impulse unchanged but move every later impulse by one record.
        bad = data("../released_kernel/records.json")
        bad["impulses"].insert(1, bad["impulses"][0])
        with self.assertRaises(AssertionError):
            read.score(data("records.json"), bad)

    def test_false_joint(self):
        # Preserve every marginal and the equal survival counts in the
        # real by real detector table while falsifying its tape reference.
        r = data("records.json")["rows"][0]
        for i, j in product(range(3), repeat=2):
            r[4][22 + 3 * i + j] += 10000 * [-2, 1, 1][i] * [-2, 1, 1][j]
        with self.assertRaises(AssertionError):
            read.observe(*r[3:])


if __name__ == "__main__":
    unittest.main()
