"""Check individual outcomes by scalar trigonometry and corrupt controls."""

from math import cos, pi
import json
import unittest

from . import read


class Price(unittest.TestCase):
    def setUp(self):
        self.r = json.loads((read.HERE / "records.json").read_bytes())
        self.d = json.loads((read.HERE / "direct.json").read_bytes())

    def test_report(self):
        d = read.report()
        self.assertEqual(d, json.loads((read.HERE / "comparison.json").read_bytes()))
        self.assertEqual(d["price_trials"], 1920)
        self.assertEqual(d["direct"]["held_price_trials"], 1824)
        self.assertEqual(d["modes"]["original"]["half"], [9, 10])
        self.assertEqual(d["modes"]["changed"]["half"], [14, 15])

    def test_all_direct_bins(self):
        # Independent scalar expansion for the registered clock. In particular
        # blank and right carry equal prices but their detector bins differ.
        for row in self.d["banks"]:
            k, T = row["kappa"], row["window"]
            for u, *arms in row["data"]:
                for mode, copies in enumerate(arms):
                    for i, counts in enumerate(copies):
                        a = (T + u) / k + i * pi / 2
                        b = (T - u) / k + i * pi / 2 + (mode == 2) * pi
                        blank = (1 - cos(a)) * (1 - cos(b)) / 4
                        left = (
                            3 / 8
                            + (cos(a) + cos(b)) / 8
                            + (cos(a + b) - 3 * cos(a - b)) / 16
                        )
                        if mode == 1:
                            blank = (1 - cos(a)) / 4
                            left = 3 / 8 + cos(a) / 8
                        for v, x in zip(counts, [blank, left, 1 - blank - left]):
                            self.assertLess(abs(v / self.d["unit"] - x), 1e-12)

    def test_distinguish_histories(self):
        # The same conserved charge and the same dwell budget.
        original = self.d["banks"][0]["data"]
        self.assertEqual(original[28][0], 28)

        def p(row, arm):
            return sum(b[1] for b in row[arm]) / (4 * self.d["unit"])

        self.assertGreater(p(original[28], 1) - p(original[0], 1), 0.37)
        self.assertAlmostEqual(p(original[28], 2), p(original[0], 2), 11)
        self.assertLess(p(original[0], 1), p(original[0], 2))
        self.assertGreater(p(original[28], 1), p(original[28], 2))

    def test_changes(self):
        self.r["banks"][0]["data"][10][1][2] = self.r["banks"][0]["data"][9][1][2]
        with self.assertRaisesRegex(ValueError, "held work"):
            read.analyze(self.r)
        self.d["banks"][0]["data"][10][3] = self.d["banks"][0]["data"][10][2]
        with self.assertRaisesRegex(ValueError, "direct prediction"):
            read.direct_check(self.r, self.d)

    def test_history_is_needed(self):
        self.r["history"][2][3], self.r["history"][2][4] = (
            self.r["history"][2][4],
            self.r["history"][2][3],
        )
        with self.assertRaisesRegex(ValueError, "held work"):
            read.analyze(self.r)
