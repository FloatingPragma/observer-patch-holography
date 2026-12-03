import copy
import json
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_04 import catalogue_phase as study


class CatalogueTerminalTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case, = [case for case in json.loads(study.INPUTS.read_bytes())
                     if (case["run"], case["tag"]) == ("level202-r3000", "lower_z")]
        index = json.loads((study.CATALOGUES / (cls.case["run"] + ".json")).read_bytes())
        cls.entry = index["weak_branches"]["lower_z"]["representative"]
        cls.base = int(index["address_base"])

    def test_source_has_distinct_receiver_and_partner_readings(self):
        actual = study.verify_terminal(self.case, self.entry, self.base)["terminal_records"]
        self.assertEqual(actual["active"], {"axis": "Z", "source_raw_corrected": [1, 0],
                                            "receiver_raw_corrected": [1, 0]})
        self.assertEqual(actual["held"], {"source_axis": "Y", "partner_axis": "Y",
                                          "source_raw_corrected": [1, 1], "partner_raw_corrected": [1, 1]})

    def test_replacing_passive_axis_or_bit_with_active_result_fails(self):
        for offset, value in ((45, 2), (46, 1)):
            with self.subTest(offset=offset):
                case = copy.deepcopy(self.case)
                case["terminals"][1]["material"][offset] = value
                with self.assertRaisesRegex(ValueError, "passive forming partner"):
                    study.verify_terminal(case, self.entry, self.base)

    def test_replacing_active_copy_with_held_bit_fails(self):
        case = copy.deepcopy(self.case)
        receiver = case["terminals"][2]
        receiver["material"][37 + receiver["electric"][7]] = 19
        with self.assertRaisesRegex(ValueError, "receiver has a different active Z record"):
            study.verify_terminal(case, self.entry, self.base)
