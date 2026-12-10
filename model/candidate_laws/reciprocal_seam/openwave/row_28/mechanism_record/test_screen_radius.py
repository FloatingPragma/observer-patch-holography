"""Controls of the row 28 mechanism record: the reader, the registered step and the pre-registered criteria."""

import json
from math import asin, pi, sin, sqrt
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.mechanism_record import screen_radius as study

H = 1 / 3


class ScreenRadiusTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rule = study.thresholds()
        cls.stored = json.loads(study.OUT.read_text())
        cls.record = study.result()
        cls.spheres = {(entry["level"], entry["enrollment"]): entry for entry in cls.record["spheres"]}

    # ----- the receipt -----

    def test_recomputation_equals_the_receipt(self):
        self.assertEqual(study.differences(self.record, self.stored), [])

    def test_receipt_names_the_pre_registration(self):
        self.assertEqual(self.stored["prereg_sha256"], study.digest(study.PREREG))
        criteria = self.stored["criteria"]
        self.assertEqual(criteria["K2_held_out_level"]["interval"], self.rule["K2"])
        self.assertEqual(criteria["K3_exponent"]["interval"], self.rule["K3"])
        self.assertEqual(criteria["K4_round_closed_screen"]["interval"], self.rule["K4"]["rho"])
        self.assertEqual({level: entry["interval"] for level, entry in criteria["K1_reader_calibration"]["levels"].items()},
                         self.rule["K1"])

    def test_every_criterion_and_control_passes(self):
        for name, entry in {**self.record["criteria"], **self.record["controls"]}.items():
            self.assertTrue(entry["passes"], name)

    def test_catalogue_counts_are_the_journal_rows(self):
        self.assertEqual([self.spheres[level, "registered"]["owners"] for level in study.LEVELS], [80, 317, 1278, 5113])
        self.assertEqual([study.journal_count(level) for level in study.LEVELS], [80, 317, 1278, 5113])

    # ----- the reader -----

    def test_torus_matches_its_closed_form(self):
        for n in (8, 16):
            out, (values, angles, _) = study.reading(study.torus(n), H)
            lowest = 8 * sin(pi / n) ** 2
            self.assertEqual(int(np.sum(np.abs(values - lowest) < 1e-9)), 6)
            self.assertAlmostEqual(out["radius_over_c_in_ticks"], sqrt(2) / (2 * asin(H * sqrt(lowest) / 2)), places=10)

    def test_flat_closed_carrier_does_not_return_the_owner_triangle(self):
        control = self.record["controls"]["Q2_flat_closed_carrier"]
        self.assertLess(abs(control["owner_area_over_analytic"] - sqrt(3) / pi), 0.005)
        self.assertGreater(abs(control["owner_area_over_analytic"] - 1), 0.4)
        self.assertFalse(study.inside(control["rho"], self.rule["K4"]["rho"]))

    def test_full_enrollment_returns_the_owner_triangle(self):
        for level in (3, 4):
            ratio = self.spheres[level, "full"]["owner_area"] / study.OWNER_TRIANGLE
            self.assertTrue(study.inside(ratio, self.rule["K1"][str(level)]))

    def test_record_equals_line_sum_on_a_fresh_window(self):
        _, _, screen, _ = study.sphere(2)
        _, angles, weights = study.lines(screen, H)
        difference = np.abs(study.stepped_record(screen, H, 700) - study.line_sum(angles, weights, 700))
        self.assertLess(float(difference.max()), 1e-10)
        self.assertAlmostEqual(float(study.line_sum(angles, weights, 1)[0]), 1.0, places=12)

    def test_float_step_is_the_registered_step(self):
        self.assertLessEqual(study.registered_step_agreement({"ticks": 16, "tolerance": 1e-12})
                             ["largest_difference_at_any_seam"], 1e-12)

    def test_kicked_seam_is_observer_0s_first_nonbridge_seam(self):
        chart, graph, screen, _ = study.sphere(1)
        a, b = chart.seams[screen.seam]
        self.assertEqual(a, 0)
        slots = [slot for slot in range(3) if int(graph[0, slot]) == b]
        earlier = [(0, int(graph[0, slot])) for slot in range(slots[0])]
        self.assertTrue(all(seam not in chart.index or chart.bridge(chart.index[seam]) for seam in earlier))
        self.assertFalse(chart.bridge(screen.seam))

    # ----- criteria that can fail -----

    def test_forecast_fails_for_a_wrong_owner_count(self):
        """With the Level 3 count in place of the Level 4 count the forecast misses by a factor near four."""
        k2 = self.record["criteria"]["K2_held_out_level"]
        counts = {level: self.spheres[level, "registered"]["owners"] for level in study.LEVELS}
        wrong = k2["read_over_forecast_of_the_squared_radius"] * counts[4] / counts[3]
        self.assertFalse(study.inside(wrong, self.rule["K2"]))

    def test_exponent_fails_when_the_step_doubles_with_the_level(self):
        control = self.record["controls"]["Q4_step_that_doubles_with_the_level"]
        self.assertLess(abs(control["exponent_levels_2_to_4"]), 0.1)
        self.assertFalse(study.inside(control["exponent_levels_2_to_4"], self.rule["K3"]))

    def test_changed_step_changes_the_radius_in_ticks(self):
        control = self.record["controls"]["Q3_changed_step"]
        self.assertAlmostEqual(control["radius_ratio"], 4 / 3, places=3)
        self.assertAlmostEqual(control["owner_area"] / self.spheres[4, "registered"]["owner_area"], 16 / 9, places=3)

    def test_blind_scan_finds_a_line_and_rejects_shifted_lines(self):
        screen = study.torus(8)
        _, angles, _ = study.lines(screen, H)
        angles = np.concatenate([angles[:3], angles[6:]])     # the lowest line is sixfold: keep three of its modes
        rule = {"ticks": 2 ** 14, "peak_floor": 1e-3, "bins": 1, "radius_tolerance": 1e-4}
        found = study.blind_scan(screen, H, angles, rule)
        self.assertEqual(len(found["peak_angles"]), 1)
        self.assertTrue(found["passes"])
        shifted = angles.copy()
        shifted[:3] += 5 * found["bin_width"]
        self.assertFalse(study.blind_scan(screen, H, shifted, rule)["passes"])

    def test_same_rejects_a_changed_number(self):
        changed = json.loads(json.dumps(self.stored))
        changed["criteria"]["K3_exponent"]["exponent_levels_2_to_4"] *= 1 + 1e-5
        self.assertFalse(study.same(changed, self.stored))
        flipped = json.loads(json.dumps(self.stored))
        flipped["all_criteria_pass"] = False
        self.assertFalse(study.same(flipped, self.stored))


if __name__ == "__main__":
    unittest.main()
