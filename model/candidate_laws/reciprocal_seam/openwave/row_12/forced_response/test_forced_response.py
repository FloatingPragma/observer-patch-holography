"""Controls of the forced trace balance: the scan, the excluded responses and the n-plus-two codes."""

from fractions import Fraction
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_12.forced_response import forced_response as study


class ForcedResponse(unittest.TestCase):
    def test_weak_single_forces_trace_balance_on_four_traces(self):
        survey = study.survey(3, full=False)
        self.assertEqual(survey["sets_passing_charge_free_traces"], 447)
        self.assertEqual(survey["unbalanced_sets_with_weak_single"], 0)
        self.assertEqual(survey["balanced_sets_with_weak_single"], 144)

    def test_all_six_traces(self):
        survey = study.survey(3)
        self.assertEqual(survey["balanced_direction"], "2:-3")
        self.assertEqual(survey["unbalanced_sets_with_weak_single"], 0)
        self.assertEqual(survey["unbalanced_sets_with_charged_doublet"], 0)
        self.assertEqual(survey["balanced_sets_with_weak_single"], 68)

    def test_reader_separates_unbalanced_directions(self):
        """Sets without the weak single do solve on other directions, so the scan can return them."""
        survey = study.survey(3)
        self.assertEqual(survey["by_direction"]["4:-3"]["sets"], 6)
        self.assertEqual(survey["by_direction"]["4:-3"]["with_weak_single"], 0)
        self.assertEqual(study.directions(3, [(1, 2), (2, 2)]), {(4, -3)})
        self.assertEqual(study.directions(3, [(3, 0), (3, 2)]), {(1, -3)})

    def test_registered_states_alone_fail_the_cubic_colour_trace(self):
        self.assertIsNone(study.directions(3, [(1, 0), (0, 1), (0, 2)]))

    def test_one_generation_solves_on_the_balanced_direction(self):
        odd = [(1, 0), (0, 1), (3, 0), (2, 1), (1, 2)]
        self.assertEqual(study.directions(3, odd), {(2, -3)})
        self.assertEqual(study.directions(3, odd, full=False), {(2, -3)})

    def test_alternatives_named_by_the_audit(self):
        rows = {row["response"]: row for row in study.alternatives(3)}
        self.assertEqual(rows["P - Q"]["anomaly_free_sets_with_weak_single"], 68)
        self.assertEqual(rows["P - Q"]["colour_reading_in_e"], "1/3")
        self.assertEqual(rows["P - 2Q"]["anomaly_free_sets_with_weak_single"], 0)
        self.assertEqual(rows["P - 2Q"]["colour_reading_in_e"], "1/6")
        for name, row in rows.items():
            if name.startswith("P - Q +"):
                self.assertEqual(row["anomaly_free_sets_with_weak_single"], 0)

    def test_n_plus_two_controls(self):
        for n in (2, 4):
            survey = study.survey(n)
            self.assertEqual(survey["unbalanced_sets_with_weak_single"], 0)
            self.assertGreater(survey["balanced_sets_with_weak_single"], 0)
            self.assertEqual(study.colour_reading(2, -n), Fraction(1, n))
        self.assertEqual(study.survey(2)["sets_passing_charge_free_traces"], 127)

    def test_no_set_of_low_load_passes(self):
        low = study.low_loads(3)
        self.assertEqual(low["sets_of_load_at_most_two_with_weak_single"], 32)
        self.assertEqual(low["passing_the_charge_free_traces"], 0)
        self.assertEqual(low["registered_cubic_colour_trace"], 1)
        self.assertEqual(low["registered_doublet_count"] % 2, 1)

    def test_two_copies_break_the_four_trace_statement_and_six_traces_hold(self):
        twice = [(0, 1), (1, 1), (1, 1), (2, 1), (2, 2), (2, 2)]
        self.assertEqual(study.directions(3, twice, full=False), {(5, -6)})
        self.assertEqual(study.directions(3, twice), set())
        found = study.copies(2, 3)
        self.assertIn("5:-6", found["four traces"])
        unbalanced = {name: entry for name, entry in found["six traces"].items() if name != "2:-3"}
        self.assertTrue(all(entry["with_charged_weak_single"] == 0 for entry in unbalanced.values()))
        self.assertEqual(found["six traces"]["2:-3"]["sets"], 1899)

    def test_no_registered_term_trades_colour_for_weak_load(self):
        for record in study.registered_terms().values():
            self.assertEqual(record["inputs"], 49)
            self.assertEqual(record["outcomes_that_change_the_colour_load_of_the_pair"], 0)
            self.assertEqual(record["outcomes_that_change_the_weak_load_of_the_pair"], 0)
            self.assertEqual(record["outcomes_that_change_upper_minus_lower_of_the_pair"], 0)

    def test_receipt(self):
        self.assertEqual(study.main(["--verify"]), 0)


if __name__ == "__main__":
    unittest.main()
