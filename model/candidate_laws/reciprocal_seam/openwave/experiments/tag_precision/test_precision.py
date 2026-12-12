"""Positive, aliasing, precision and archived exclusion controls."""
import json
import unittest
from unittest.mock import patch

from mpmath import mp

from model.candidate_laws.reciprocal_seam.openwave.experiments.tag_precision import check


class TestPrecision(unittest.TestCase):
    def test_receipt_with_low_caller_precision(self):
        with mp.workdps(12):
            data = check.report()
            self.assertEqual(mp.dps, 12)
        self.assertEqual(data, json.loads((check.HERE / "receipt.json").read_text()))
        self.assertEqual((data["delays"], data["no_arrivals"]), (12, 3))
        self.assertTrue(data["normalization_below_1e_45"])
        self.assertTrue(data["predictions_below_1e_45"])
        self.assertLess(float(data["max_weight_error"]), 1e-10)
        self.assertGreater(float(data["perturbed_mode_error"]), 1e-10)
        self.assertGreater(float(data["rounded_mode_error"]), 1e-10)
        self.assertEqual(data["compatible"], 0)
        self.assertEqual(data["angles_outside_precision"], 44)
        self.assertEqual(len({(tuple(r["tags"]), tuple(r["modes"])) for r in data["assignments"]}), 36)
        self.assertTrue(all(r["outside"] for r in data["assignments"]))

    def test_distinct_instrument(self):
        # Squared entries of the reflection across the plane normal to (1,1,1).
        m = mp.clone()
        m.dps = 60
        truth = [[m.mpf(1 if i == j else 4)/9 for i in range(3)] for j in range(3)]
        clocks = [m.mpf(k)/4 for k in (3, 2, 1)]
        survival = []
        for x in clocks:
            z = x + m.j*m.sqrt(1-x*x)
            survival.append([abs(a+b*z+c*z**3)**2 for a, b, c in truth])
        _, result, _ = check.solve(m, clocks, survival)
        self.assertLess(max(map(abs, result-m.matrix(truth))), m.mpf("1e-45"))
        with self.assertRaisesRegex(ValueError, "aliased"):
            check.solve(m, [clocks[0]]*3, survival)

    def test_tampered_record(self):
        with patch.dict(check.DIGESTS, {"columns.json": "changed"}):
            with self.assertRaisesRegex(ValueError, "columns"):
                check.audit(60)
