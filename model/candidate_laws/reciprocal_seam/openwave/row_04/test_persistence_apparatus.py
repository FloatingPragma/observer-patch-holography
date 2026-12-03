import unittest
from unittest.mock import patch

from model.candidate_laws.reciprocal_seam.openwave.row_04 import persistence_apparatus as experiment


class DelayedRecoveryTest(unittest.TestCase):
    def test_control_arms_match_the_raw_source_and_receiver_before_booking(self):
        controls = experiment.planted_controls()
        self.assertEqual(controls["free_field_updates"], 1)
        for name, external in (("field_only", -3), ("unrepaired_double", 0),
                               ("installed_charged_single", 0)):
            with self.subTest(preparation=name):
                self.assertEqual(controls["incoming"][name], {
                    "source_cut_thirds": -3, "external_source_charge_thirds": external,
                    "receiver_reference_thirds": 0, "booking_seam_thirds": "-2/3"})

    def test_equal_negative_charge_has_two_different_load_readings(self):
        controls = experiment.planted_controls()
        self.assertEqual(controls["unrepaired_double_receiver_load_charge"], [2, -3])
        self.assertEqual(controls["installed_charged_single_receiver_load_charge"], [1, -3])
        self.assertEqual(controls["field_only_source_cut_thirds"], -3)
        self.assertEqual(controls["field_only_receiver_load_charge"], [0, 0])

    def test_reversed_meter_sign_does_not_match_the_closed_cut(self):
        field = experiment.ElectricField([(0, 1)])
        with patch.object(experiment, "receiver_read", side_effect=lambda n, q, delta: (n, q + delta)):
            with self.assertRaisesRegex(ValueError, "Link impulse and receiver cut disagree"):
                experiment.appointment(field, 0, 1, experiment.WEAK_DOWN, experiment.VACANT, 0, command=True)

    def test_frozen_curl_rejects_an_apparently_stable_read(self):
        edges = {(0, 5): 0, **{(n, n + 1): 0 for n in range(5)}}
        edges[0, 1] = -3
        route = (0, 1, 1, -3, -3, 0, 0)
        with patch.object(experiment.ElectricField, "step", return_value=None):
            with self.assertRaisesRegex(ValueError, "no independent field motion"):
                experiment.measure(edges, [route])


if __name__ == "__main__":
    unittest.main()
