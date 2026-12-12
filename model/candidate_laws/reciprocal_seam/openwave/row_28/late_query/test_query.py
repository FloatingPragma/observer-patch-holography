"""Distinguish addressed recall, a per-class predictor and a hidden permutation."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
import json
import math
import unittest

import numpy as np
from . import read


class Queries(unittest.TestCase):
    def test_placements(self):
        for n in range(1, 8):
            for word in combinations_with_replacement(range(3), n):
                variants = set(permutations(word))
                entry = np.array([[word.count(i) for i in range(3)]])
                answer = read.summarize(entry)
                self.assertAlmostEqual(
                    answer["permutation_log_nats"], math.log(len(variants)), places=4
                )
                self.assertEqual(
                    answer["max_disagreements"],
                    max(
                        sum(a != b for a, b in zip(word, other, strict=True))
                        for other in variants
                    ),
                )
                self.assertEqual(
                    answer["correct_from_class"], max(word.count(j) for j in range(3))
                )

    def test_witness(self):
        sample = json.loads(read.WITNESS.read_text())
        a, b = sample["offset_and_load"]
        self.assertNotEqual(a[0], b[0])
        self.assertNotEqual(a[1], b[1])
        self.assertEqual(sorted([a[1], b[1]]), sorted([b[1], a[1]]))
        self.assertEqual(read.summarize(np.array([[0, 1, 1]]))["max_disagreements"], 2)

    def test_late(self):
        with np.load(read.RECEIPT) as f:
            t = f["arrivals"]
        report = read.report(t)
        self.assertEqual(report, json.loads((read.HERE / "recall.json").read_text()))
        self.assertEqual(
            report["held_correct"], report["after_3000"]["correct_from_class"]
        )
        self.assertLess(report["held_correct"], report["after_3000"]["addresses"])
        t[1, 0, 1] += 1
        with self.assertRaises(AssertionError):
            read.report(t)

    def test_permitted_storage(self):
        # At sufficient budget the entropy inequality allows perfect recall.
        floor = Q(".79628")
        self.assertLess(floor - read.logs(Q(3))[0], 0)
        self.assertGreater(floor - read.P / Q(".93"), read.uncertainty(Q(".0876")))
        self.assertLess(floor - read.P / Q(".93"), read.uncertainty(Q(".088")))

    def test_interval(self):
        for q in [Q(1), Q(5), Q(7, 5), Q(2, 1) / Q(".0876")]:
            lo, hi = read.logs(q)
            self.assertTrue(lo <= hi and hi - lo < Q(1, 10**19))
            self.assertAlmostEqual(float(lo), math.log(float(q)), places=14)


if __name__ == "__main__":
    unittest.main()
