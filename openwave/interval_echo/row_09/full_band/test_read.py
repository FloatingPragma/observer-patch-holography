"""Scientific failure cases for inference from the exposed four-label tape."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read import HERE, branch, calibrate, panel  # noqa: E402


class FullBandTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with gzip.open(HERE.parent / "clock_resolution/results.json.gz") as stream:
            tape = json.load(stream)["panels"]["45"]
        cls.group = tape["apertures"]["2"]["holds"]["4"]["isolated_exchange_product"]
        cls.rows = calibrate(45, tape["parent_clock"]["parent_phase_interval"])["bins"]

    def test_ambiguous_edge_clicks_alone(self):
        group = deepcopy(self.group)
        tape = group["common_tape_per_arm"]["excited_parent"]
        charges = tape["count_banks"]["parent_only"]["counts_from_algebraic_law"][0]
        for index in (0, 2, 4):
            charges[1][6] += charges[1][index]
            charges[1][index] = 0
        result = panel(group, self.rows, 1.85e-6, 1e-8, "parent_only")
        self.assertLess(result["lower_per_original_rail_and_exchange_launch"], 0)

    def test_same_hot_and_cold(self):
        group = deepcopy(self.group)
        group["common_tape_per_arm"]["cold_parent"] = group["common_tape_per_arm"][
            "excited_parent"
        ]
        result = panel(group, self.rows, 1.85e-6, 1e-8, "parent_only")
        self.assertLess(result["lower_per_original_rail_and_exchange_launch"], 0)

    def test_parent_clock_crossing_two_modes(self):
        with self.assertRaisesRegex(ValueError, "exactly one"):
            calibrate(45, [0.15, 0.16])

    def test_charge_relabel_rejects_vacuum_signal(self):
        tape = deepcopy(self.group["common_tape_per_arm"]["excited_parent"])
        charges = tape["count_banks"]["parent_only"]["counts_from_algebraic_law"][0]
        for index in range(0, 8, 2):
            charges[0][index] += charges[1][index]
            charges[1][index] = 0
        result = branch(
            tape, self.rows, 1.85e-6, tape["amplitude_allowance"], "parent_only"
        )
        self.assertEqual(result["full_band_light_interval"][0], 0)


if __name__ == "__main__":
    unittest.main()
