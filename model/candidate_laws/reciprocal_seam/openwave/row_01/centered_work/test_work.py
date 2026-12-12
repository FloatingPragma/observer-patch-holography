"""Independent one-link predictions tested against the full sphere receipt."""

from fractions import Fraction as F
import json
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_01.centered_work.measure import HERE, center, contrast


class WorkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = json.loads((HERE / "readings.json").read_text())["sources"]

    def test_exchange_calibration(self):
        self.assertEqual([s["rank"] for s in self.records], [8, 32, 36])
        for s in self.records:
            lo, hi = (F(r["exchange"]) for r in s["brackets"])
            self.assertEqual(center(lo, hi) + F(s["tree_link"]), F(-3, 2))
            self.assertEqual(s["idle_work"], s["exchange_work"])
            for row in s["brackets"]:
                self.assertEqual(
                    sorted(map(F, row["strict"])),
                    sorted([F(row["exchange"]), F(0)] * 2),
                )
        for pair in ((1, 1), (-1, -2), (0, 1)):
            with self.assertRaises(ValueError):
                center(*pair)

    def test_nonfield_allowance_and_remote_response(self):
        for s in self.records:
            self.assertEqual(s["strict"]["costs"], ["0"] * 4)
            self.assertEqual(s["strict"]["ratios"], ["1", None])
            self.assertNotEqual(F(s["exchange_changes"][0]), 0)
            self.assertIsNone(contrast([F(0)], F(0)))
            for arm in s["altered_response"].values():
                t = F(arm["share"])
                allowance = t * (1 - t) / 2
                self.assertNotEqual(allowance, 0)
                self.assertTrue(all(F(x) + allowance == 0 for x in arm["costs"]))
                self.assertEqual(F(arm["ratios"][0]), t**2 + (1 - t) ** 2)
                self.assertIsNone(arm["ratios"][1])
                self.assertEqual(arm["disjoint_changes"][1], ["0"] * 4)

    def test_initial_minimum_does_not_remove_transverse_work(self):
        for s in self.records:
            grad = s["gradient"]
            full = F(grad["full_exchange"])
            self.assertNotEqual(full, 0)
            self.assertEqual(full, F(1, 2) + F(grad["opening"]) / 3)
            self.assertEqual(
                full - F(grad["minimum_difference"]), (1 - F(grad["resistance"])) / 2
            )
            self.assertGreater(F(grad["transverse_excess"]), 0)
