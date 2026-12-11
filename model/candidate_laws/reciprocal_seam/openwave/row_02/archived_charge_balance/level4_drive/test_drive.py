import json
import unittest
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent


class LevelFourDrive(unittest.TestCase):
    def test_pulse_transfer_work_and_third_owner(self):
        panels = json.loads((HERE / "drive.json").read_text())["panels"]
        by_key = {(p["pulse"], p["operation"]): p for p in panels}
        self.assertEqual(len(by_key), len(panels))
        self.assertEqual(set(by_key), {(n, op) for n in (-3, 0, 3) for op in ("repair", "withhold", "exchange")})
        for pulse in (-3, 0, 3):
            ordinary = by_key[pulse, "repair"]
            parked = by_key[pulse, "withhold"]
            exchanged = by_key[pulse, "exchange"]
            self.assertEqual({k:v for k,v in ordinary.items() if k != "operation"},
                             {k:v for k,v in parked.items() if k != "operation"})
            for record, change in [(ordinary, 0), (exchanged, 3)]:
                # The pulse at a regular face advances by h=1/3, opposite the sender's seam orientation.
                before = Fraction(-2-pulse, 3)
                self.assertEqual(Fraction(record["incoming_thirds"]), before)
                after, reverse = map(Fraction, record["outgoing_thirds"])
                self.assertEqual((after, reverse), (before+change, -before-change))
                w, inv = map(Fraction, record["link_work_forward_and_inverse"])
                self.assertEqual((w, inv), ((2*before+change)*change/36, -(2*before+change)*change/36))
                self.assertEqual(record["delivered_stocks"], [0,5] if change else [5,0])
            # One shared unit-area face: three added thirds give h^2 * 3 at the remote seam.
            remote = "third_owner_one_field_step_later_thirds"
            self.assertEqual(Fraction(exchanged[remote])-Fraction(ordinary[remote]), Fraction(1,3))

    def test_clock_and_material_are_distinct_registered_readers(self):
        source, receiver, original_partner = (
            json.loads(line)["record"] for line in (HERE / "source.jsonl").read_text().splitlines()
        )
        sending = source["terminal"]
        self.assertEqual((sending["clock_exposure_pi_over_six"], sending["trial_index"]), ([98,182], 111))
        self.assertEqual(sending["weak_axes"], [0,0])
        copy, = receiver["terminal"]["receiver_comparison_copies"]
        self.assertEqual((copy["raw_sender_read"],copy["corrected_sender_read"]),
                         tuple(x["active"] for x in sending["weak_joint_bits"]))
        held = original_partner["terminal"]["original_partner_read"]
        self.assertEqual((held["raw_plus"],held["corrected_plus"]),
                         tuple(x["original_partner"] for x in sending["weak_joint_bits"]))
        self.assertEqual(receiver["terminal"]["status"], "no_single_stock")
        self.assertNotIn("clock_exposure_pi_over_six", receiver["terminal"])
