"""Check the saved output, independent counts and real failures on temporary copies."""

import json
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
API = runpy.run_path(str(ROOT / "headline.py"))


class Replay(unittest.TestCase):
    def test_receipt(self):
        receipt = json.loads((ROOT / "RECEIPT.json").read_bytes())
        result = API["replay"]()
        self.assertEqual(receipt["headline"], result)
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        self.assertEqual(sha256(payload.encode()).hexdigest(), receipt["stdout_sha256"])

    def test_separate_arms(self):
        # X enters its prior service single with probability 9/16.
        # Its partner's single and colour-3 masses are 7/8 and 3/8.
        x_single = Q(9, 16) * Q(7, 8) + Q(7, 16) / 2
        x_three = Q(7, 16) * Q(3, 8) / 2
        true, wrong = (1 + x_single) / 64, x_three / 64
        self.assertEqual((true, wrong), (Q(219, 8192), Q(21, 16384)))
        self.assertEqual(wrong / (true + wrong), Q(7, 153))

    def test_signed_and_copied(self):
        p = Q(219, 8192)
        score = API["witness"]
        for a, b in ((p, 0), (0, p)):
            self.assertEqual(score(0, a, b, 0), p)
        self.assertEqual(score(0, p / 2, p / 2, 0), 0)
        # Leakage pays both equal-colour rates. At the error threshold a
        # worst-direction perturbation of the four rates can erase the sign.
        e = p / 4
        self.assertEqual(score(e, e, p - e, e), 0)
        self.assertEqual(score(2 * e, e, p - e, e), -e)
        self.assertEqual(score(e, e, p - e, 2 * e), -e)

    def test_optimised_cli_rejects_altered_measurements(self):
        # No dependence on assert or on the caller's imports. Only temporary
        # copies change. The named diagnostic must come from the scientific gate.
        cases = (
            ("panel", ("homes", str(API["T"]), "visits"), "00", "initial stock"),
            ("custody", ("shot_zero", "early"), 0, "shot zero"),
            ("custody", ("fresh_by_launch_colour", "3", 0, 3), "0", "fresh guard bins"),
            ("custody", ("release", 2, 1), 0.5, "terminal probabilities"),
            (
                "returns",
                ("order_start_homeprob_gap", 0, 3, 1),
                "0",
                "four-home histories",
            ),
            (
                "returns",
                ("end_return_per_length", "5", "176069/2097152"),
                81,
                "all-length census",
            ),
        )
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp) / "headline.py"
            shutil.copyfile(ROOT / "headline.py", script)
            target = Path(tmp) / "data"
            shutil.copytree(ROOT / "data", target)
            for key, path, value, reason in cases:
                with self.subTest(key=key, path=path):
                    p = target / f"{key}.json"
                    original = p.read_bytes()
                    obj = row = json.loads(original)
                    for k in path[:-1]:
                        row = row[k]
                    row[path[-1]] = value
                    p.write_text(json.dumps(obj))
                    result = subprocess.run(
                        [sys.executable, "-I", "-B", "-O", str(script)],
                        check=False,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    p.write_bytes(original)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("ValueError: " + reason, result.stderr)


if __name__ == "__main__":
    unittest.main()
