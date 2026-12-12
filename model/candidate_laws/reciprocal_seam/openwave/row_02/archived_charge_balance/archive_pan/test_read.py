import unittest
from pathlib import Path

from .read import compare, frozen


class ArchivePanTest(unittest.TestCase):
    def setUp(self):
        law = Path("model/candidate_laws/reciprocal_seam")
        self.base, self.birth, self.rim, self.responses = frozen(law)
        self.by_offset = {int(row["observer"]) - self.base: row for row in self.responses}

    def result(self):
        return compare(self.base, self.birth, self.rim, self.responses)

    def test_native_flight_aperture(self):
        panel = self.result()
        self.assertEqual(panel["path_initial_charge_thirds"], [0, -3, 0, 1, 1, 1])
        self.assertEqual(panel["path_primary_charge_thirds"], panel["path_initial_charge_thirds"])
        self.assertEqual(panel["path_final_loads"], [0, 1, 1, 1, 1, 1])
        self.assertEqual(panel["birth_initial_final_outward_thirds"], [[0, -3, -3], [-3, 0, 3]])
        self.assertEqual([a for a, status in panel["terminal_statuses"].items() if status == "acquired"],
                         [1557806856])
        unequal, equal = panel["controls"]
        self.assertEqual(unequal["forward_and_return_thirds"], [[-4, 0], [4, 0]])
        self.assertEqual(unequal["compared_sign_bits"], [1, 0])
        self.assertEqual(unequal["loads"], [1, 2])
        self.assertEqual(unequal["exposure_pi_over_six"], [97, 181])
        self.assertEqual(equal["forward_and_return_thirds"], [[0, 0], [0, 0]])
        self.assertEqual(equal["exposure_pi_over_six"], [98, 182])

    def test_signed_returns_cannot_be_substituted(self):
        r = self.by_offset[1557806859]["electric"]["idle_exchange_and_return"]
        r["outward_after_return"] = 4
        with self.assertRaisesRegex(ValueError, "return flux"):
            self.result()

    def test_match_signed_control_to_correct_slot(self):
        r = self.by_offset[1557806859]["record"]["terminal"]["receiver_comparison_copies"][0]
        r["slot"] = 1
        with self.assertRaisesRegex(ValueError, "receiving copy"):
            self.result()

    def test_disagreeing_corrected_sign(self):
        r = self.by_offset[1557806859]["record"]["terminal"]["receiver_comparison_copies"][0]
        r["corrected_sender_read"] = 1
        with self.assertRaisesRegex(ValueError, "receiving copy"):
            self.result()

    def test_missing_clock_may_not_be_replaced_by_service_rank(self):
        term = self.by_offset[1557806856]["record"]["terminal"]
        term["clock_exposure_pi_over_six"] = []
        with self.assertRaisesRegex(ValueError, "local exposures"):
            self.result()

    def test_wrong_address_or_double_counted_row(self):
        self.responses[-1] = self.responses[0]
        with self.assertRaisesRegex(ValueError, "each owner"):
            self.result()

    def test_strict_receipt_binds_the_two_formation_owners(self):
        record = self.by_offset[1557806150]["record"]
        record["formed_partner_slot"] = 0
        with self.assertRaisesRegex(ValueError, "formation or custody"):
            self.result()

    def test_strict_slot_with_an_unrelated_appointment(self):
        book = self.by_offset[1557806150]["record"]["book_receipts"][1]
        book["book_dependency_depth"] = 48
        with self.assertRaisesRegex(ValueError, "source booking"):
            self.result()

    def test_reciprocal_primary_corruption_with_intact_local_charge_budget(self):
        seams = self.by_offset[1557806150]["electric"]["seams"]
        seams[0]["outward_change"] -= 1
        seams[1]["outward_change"] += 1
        with self.assertRaisesRegex(ValueError, "nonreciprocal"):
            self.result()
