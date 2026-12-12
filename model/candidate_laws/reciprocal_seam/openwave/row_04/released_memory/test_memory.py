from fractions import Fraction
import json
import unittest

import numpy as np

from . import check, measure as m


class Memory(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(m.OUT.read_bytes())

    def test_independent_predictions(self):
        for banks in check.replay(self.data):
            self.assertGreater(min(x[1] for x in banks), 0.9723)
            self.assertLess(max(x[2] for x in banks), 0.00002)

    def test_full_alphabet_and_controls(self):
        self.assertEqual(len(set(m.partitions())), 15)
        for r, n in zip(self.data["results"], [594, 1144, 712]):
            a = next(x["observed"] for x in r["banks"] if x["wait"] == n)
            low = m.opt(m.decode(a["release"]["counts"]))
            self.assertLess(low[2] + 0.0003, 0.94)
            self.assertGreater(low[3] - 0.0003, 0.94)
            self.assertLess(max(a["fresh_or_marked"]["scores"]), 0.5001)
            self.assertLess(np.ptp(a["isolated"]["scores"]), 0.0001)
            self.assertLess(
                min(b["observed"]["twice_kick"]["scores"][-1] for b in r["banks"])
                + 0.0003,
                0.94,
            )

    def test_erase_or_drop(self):
        r = self.data["results"][1]
        a = r["banks"][1]["observed"]
        lost = a["fresh_or_marked"]["counts"]
        with self.assertRaises(ValueError):
            m.certify(lost, r["moments"][2])
        counts = a["release"]["counts"]
        counts[0][0][3][1] -= 1
        for read in (m.certify, m.decode, check.joint):
            with self.assertRaises(ValueError):
                if read is m.certify:
                    read(counts, r["moments"][2])
                else:
                    read(counts)

    def test_classical_saturation(self):
        # An X measurement followed by X re-preparation, with the report
        # copying that measurement, saturates the joint (unfiltered) bound.
        p = np.real(m.TAGS)
        records = np.column_stack(((1 + p) / 2, -(1 - p) / 2, p * 0, p * 0))
        self.assertEqual(check.score(np.ones(4), records), 0.75)
        self.assertEqual(check.score(np.ones(4), np.outer(m.TAGS, [0.25] * 4)), 1)
        for r in self.data["results"]:
            self.assertGreater(
                Fraction(r["certificate"]["all_wait_floor"]), Fraction(94, 100)
            )

    def test_optical_guard(self):
        with self.assertRaises(ValueError):
            m.chart_bounds(np.array([[1, -1]]), np.array([1, 1]), [0])
