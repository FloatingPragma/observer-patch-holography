"""Offline OW-14 receipt checks, including mutations and optimized Python."""

from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

SCRIPT = Path(__file__).resolve().with_name("headline.py")
H = runpy.run_path(str(SCRIPT))


class Evidence(unittest.TestCase):
    def setUp(self):
        self.raw = {k: (H["DATA"] / f"{k}.json").read_bytes() for k in H["DIGEST"]}
        self.docs = {k: json.loads(v) for k, v in self.raw.items()}
        self.p = self.docs["mobile_charge"]

    def reject(self, why):
        with self.assertRaisesRegex(ValueError, why):
            H["replay"](self.docs)

    def test_stdout_and_scope(self):
        out = subprocess.run(
            [sys.executable, "-I", "-B", str(SCRIPT)], check=True, capture_output=True
        )
        answer = json.loads(out.stdout)
        self.assertEqual(answer, H["replay"](self.docs))
        self.assertIn("HOLD", answer["scope"])
        self.assertFalse(answer["physical_neutron_mass_order_established"])
        self.assertFalse(answer["negative_outer_rim_established"])
        self.assertEqual(answer["counts_checked_per_preparation"], 8)
        self.assertEqual(
            answer["radians_per_four_counts"],
            dict(
                mobile_N=[3.006056, 3.068161],
                mobile_P_without_left_cut=[3.123962, 3.204911],
                mobile_P_with_left_cut=[3.457296, 3.538245],
                held_nine_N_minus_P=0.189704,
            ),
        )
        for key, raw in self.raw.items():
            self.assertEqual(sha256(raw).hexdigest(), H["DIGEST"][key])
            self.assertEqual(raw, (H["DATA"] / f"{key}.json").read_bytes())

    def test_no_disturbance(self):
        self.docs["marked_charge"]["N"]["records"][3]["shells"] = self.p["N"][0][
            "shells"
        ]
        self.reject("marked reversal")

    def test_mismatched_reference(self):
        self.docs["marked_charge"]["P"]["records"][1]["shells"][0][0] += 1
        self.reject("identical first visit")

    def test_missing_delay(self):
        self.p["P"].pop()
        self.reject("four offsets twice")

    def test_mislabeled_clock(self):
        self.p["layers"][2].remove(8)
        self.reject("common guide")

    def test_coherence_can_fail_when_both_lines_pass(self):
        # All four centre scores exceed .081, yet the least coherent score does not.
        self.p["N"][7]["shells"][0] = [100000000, 100000000, 120000000, 100000000]
        self.reject("positive centre")

    def test_hidden_rim(self):
        self.p["N"][3]["shells"][5] = [0] * 4
        self.reject("positive rim")

    def test_moment_can_fail_even_at_the_right_total(self):
        # Move charge from radius one to three while keeping the headline signs.
        self.p["N"][5]["shells"][1] = [
            z + 12000000 for z in self.p["N"][5]["shells"][1]
        ]
        self.p["N"][5]["shells"][3] = [
            z - 12000000 for z in self.p["N"][5]["shells"][3]
        ]
        self.reject("second moment")

    def test_extended_centre(self):
        shells = self.p["N"][0]["shells"]
        shells[1][0] += 1_000_000
        shells[4][0] -= 1_000_000
        self.reject("one-link core")

    def test_false_positive_shell(self):
        self.p["P"][2]["shells"][2][0] = -31000000
        self.reject("positive preparation shell")

    def test_occupancy_and_calibration_controls(self):
        self.docs["profile_control"]["N"]["panels"][3]["tag_thirds"][2] += 1
        self.reject("uniform profile")

    def test_bad_conditional_score(self):
        self.docs["mobile_nine"]["panels"][2]["right_shell"][0] += 100
        self.reject("centres must reconstruct")

    def test_missing_compensator(self):
        self.p["external_P"] = 0
        self.reject("held compensator field")

    def test_exchange_meter_changed(self):
        self.p["N"][0]["odd"][0][0] += 1000
        self.reject("stationary line")

    def test_held_reversal_omitted(self):
        self.docs["nine_meter"]["P"]["stops"][0]["square"][-1] = 0
        self.reject("held price calibration")

    def test_optimized_cli_checks_science_then_bytes(self):
        with TemporaryDirectory() as directory:
            for key, blob in self.raw.items():
                (Path(directory) / f"{key}.json").write_bytes(blob)
            self.p["N"][0]["shells"][2][0] = 0
            for raw, why in (
                (json.dumps(self.p).encode(), b"neutral intermediate shell"),
                (self.raw["mobile_charge"] + b" ", b"mobile_charge digest"),
            ):
                (Path(directory) / "mobile_charge.json").write_bytes(raw)
                out = subprocess.run(
                    [
                        sys.executable,
                        "-I",
                        "-B",
                        "-O",
                        str(SCRIPT),
                        "--input",
                        directory,
                    ],
                    capture_output=True,
                )
                self.assertNotEqual(out.returncode, 0)
                self.assertIn(why, out.stderr)


if __name__ == "__main__":
    unittest.main()
