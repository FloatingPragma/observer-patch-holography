"""Check fixed receipts, gain controls and a transfer with a hidden answer."""

from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json
import unittest

from . import infer


class Boost(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((infer.HERE / "readings.json").read_text())
        cls.rows = [r["reading"] for r in cls.data["rows"]]
        cls.grid = cls.data["grid"]

    def test_primary(self):
        acquired = json.loads((infer.HERE / "returns.json").read_text())
        self.assertEqual(
            sha256(json.dumps(acquired).encode()).hexdigest(), self.data["digest"]
        )
        expected = json.loads((infer.HERE / "result.json").read_text())
        self.assertEqual(infer.result(), expected)
        for key in ["rest", "ball", "moving", "conformal"]:
            item = expected[key]
            self.assertGreater(item["prediction"][0], item["observed"][1])
            self.assertGreater(item["guaranteed_extra_margin"], 0)
        self.assertEqual(expected["opposite"]["changed_rejected"], 160)

    def test_shared_gain(self):
        # Per-observer gains, and different pulse normalizations at the source.
        raw = self.rows
        scaled = [
            [
                [value * (i + 2) * (j + 1) ** 2 for value in pair]
                for j, pair in enumerate(row)
            ]
            for i, row in enumerate(raw)
        ]
        self.assertEqual(
            infer.triangle(raw, self.grid), infer.triangle(scaled, self.grid)
        )
        self.assertTrue(infer.triangle(raw, self.grid, Q("0.04"))["excluded"])
        self.assertFalse(infer.triangle(raw, self.grid, Q("0.05"))["excluded"])

    def test_held(self):
        m = [r[:11] for r in self.rows[:11]]
        # Use a new last column known to be the sum of two real columns.
        for row in m:
            row[-1] = [x + y for x, y in zip(row[1], row[2], strict=True)]
        t = infer.comparison(m, self.grid)
        self.assertIsNone(t["guaranteed_extra_margin"])
        self.assertLess(t["prediction"][0], t["observed"][1])
        self.assertGreater(t["prediction"][1], t["observed"][0])
        m[-1][-1] = [0, 0]
        self.assertEqual(infer.comparison(m, self.grid)["prediction"], t["prediction"])

    def test_duplicate(self):
        m = [[Q(x + y, 2 * self.grid) for x, y in row] for row in self.rows]
        self.assertLess(infer.margin(m, Q(1, 1000)), 0)
        m[-1] = m[0]
        self.assertIsNone(infer.margin(m, 0))

    def test_opposite(self):
        d = deepcopy(self.data)
        a, b = d["rows"][4]["opposite"][3]
        d["rows"][4]["opposite"][3] = [a + self.grid // 1000, b + self.grid // 1000]
        with self.assertRaises(ValueError):
            infer.transfer(d)
