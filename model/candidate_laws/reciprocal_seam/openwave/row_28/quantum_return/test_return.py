import json
from pathlib import Path
import unittest
import numpy as np
from . import measure, price, rate


class TestReturn(unittest.TestCase):
    def test_price(self):
        actual = rate.measure()
        self.assertEqual(
            actual, json.loads(Path(__file__).with_name("ceilings.json").read_text())
        )
        self.assertLess(actual["full"]["all_counts"], float(rate.P))
        self.assertGreater(
            actual["without_star_statistics"]["all_counts"], float(rate.P)
        )

    def test_damaged_reference(self):
        m = 10
        a = np.eye(m, dtype=np.int64) * price.D
        b = np.zeros_like(a)
        t = np.full(m, 3 * price.GRID)
        self.assertEqual(price.certify(a, b, a, b, t, 3001), m)
        with self.assertRaises(AssertionError):
            price.certify(a, b, a, b, t, 2900)
        with self.assertRaises(AssertionError):
            price.certify(a, b, a, b, np.zeros(m, dtype=np.int64), 3001)
        a[1] = a[0]
        with self.assertRaises(AssertionError):
            price.certify(a, b, a, b, t, 3001)

    def test_joint_detector(self):
        data = measure.acquire()
        self.assertEqual(
            data, json.loads(Path(__file__).with_name("readings.json").read_text())
        )
        for trial in data["controls_held_same_other"]:
            v = trial["success_by_number_of_grants"]
            self.assertLess(v[-2], 0.99)
            self.assertGreater(v[-1], 0.99)
        self.assertEqual(measure.chance(1), 0.5)
        self.assertEqual(measure.chance(0), 1)
