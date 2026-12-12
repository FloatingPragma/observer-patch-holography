from fractions import Fraction as Q
import json
import unittest

import numpy as np

from . import check, measure, ordinary


class Ordinary(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(ordinary.RAW.read_bytes())

    def test_count_only(self):
        raw = ordinary.report(self.data)
        self.assertEqual(raw, json.loads(ordinary.OUT.read_bytes()))
        for r in self.data["results"]:
            for b in r["banks"]:
                b["observed"]["release"]["counts"][1:] = [None] * 3
        self.assertEqual(raw, ordinary.report(self.data))

    def test_incomplete(self):
        self.data["results"][0]["banks"][1]["observed"]["release"]["counts"][0][0][0][
            2
        ] -= 1
        with self.assertRaises(ValueError):
            ordinary.report(self.data)

    def test_one_count_controls(self):
        bank = self.data["results"][0]["banks"][1]["observed"]
        moments = [r["moments"] for r in self.data["results"]]
        for k, r in bank.items():
            signed = ordinary.contrast(r["counts"][0][0], measure.TRIALS)
            x = Q(sum(signed), measure.TRIALS) - Q(2, 10000)
            if k in ("release", "isolated"):
                self.assertEqual(ordinary.single(x, moments), Q(47237, 50000))
            else:
                with self.assertRaises(ValueError):
                    ordinary.single(x, moments)

    def test_all_partitions(self):
        saved = json.loads(ordinary.OUT.read_bytes())
        for arm, tag in zip(self.data["results"], saved["arms"], strict=True):
            for b, t in zip(arm["banks"], tag["banks"], strict=True):
                rows = check.joint(b["observed"]["release"]["counts"])
                c = rows[0]
                # Separate partitions, and all input tags held out of the fit.
                a = measure.opt(c * 4)
                self.assertLess(abs(t["four_lower"] + 0.0003 - a[3]), 1.1e-8)
                self.assertLess(abs(t["three_upper"] - min(1.0, 0.0003 + a[2])), 1.1e-8)
                self.assertLess(np.max(abs(rows - np.outer(measure.TAGS, c))), 0.00004)

    def test_unread_boundary(self):
        # Diagonal two-outcome effects saturate the endpoint / remote bound
        # after measuring the complementary sign on the residual qubit.
        for p in [0.5, 0.6, 0.93, 1.0]:
            a, b = np.sqrt([p, 1 - p])
            R = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
            probability = sum(abs(R @ np.diag(v) @ R) ** 2 for v in [[a, b], [b, a]])
            np.testing.assert_allclose(probability.sum(axis=0), 1)
            self.assertAlmostEqual(probability.trace() / 2, 0.5 + a * b)
