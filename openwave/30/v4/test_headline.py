"""Exercise the offline check, including a failed scientific gate in optimized Python."""

from itertools import product
import json
from math import acos, sqrt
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
        self.raw = H["FILE"].read_bytes()
        self.x = json.loads(self.raw)
        self.g = self.x["charged"][0]

    def reject(self, reason):
        with self.assertRaisesRegex(ValueError, reason):
            H["replay"](self.x)

    def test_read_only_output(self):
        result = subprocess.run(
            [sys.executable, "-B", "-I", str(SCRIPT)], capture_output=True, check=True
        )
        self.assertEqual(self.raw, H["FILE"].read_bytes())
        self.assertEqual(json.loads(result.stdout), H["replay"](self.x))

    def test_missing_site_and_stops(self):
        for g in self.x["charged"]:
            off = H["trial"](H["prices"](g), [[2, 4, 6, 8], [1, 3, 5, 7]], 0.1)
            with self.assertRaisesRegex(ValueError, "inconsistent stops"):
                H["read"](off)
        self.x["holders"].pop()
        self.reject("path")

    def test_field(self):
        self.g["external"][-1][2] *= -1
        self.reject("compensators|field")

    def test_clock(self):
        self.g["records"][1]["returns"].reverse()
        self.reject("raw probability")

    def test_spatial_sign(self):
        a, b = self.g["records"][1:3]
        a["fringes"], b["fringes"] = b["fringes"], a["fringes"]
        self.reject("raw probability")

    def test_missing_wide_failure(self):
        self.g["records"].pop()
        self.reject("pitch")

    def test_field_relabelling(self):
        self.x["charged"].reverse()
        self.reject("field relabelling")

    def test_gate_and_band(self):
        with self.assertRaisesRegex(ValueError, "ordered prediction"):
            H["error"]([0.099, 0.101], [0.01, 0.02], [0.025, 0.026], 0.5, 0.5)
        with self.assertRaisesRegex(ValueError, "band bound"):
            H["band"]([0.025, 0.026], 0.45, 0.5)

    def test_probability_extrema(self):
        for r in [z for g in self.x["charged"] for z in g["records"]]:
            nominal = acos(sqrt((5 * sum(r["returns"][1]) - 1) / 2)) / 2
            for a, b, c in product((-H["EPS"], H["EPS"]), repeat=3):
                z = dict(
                    fringes=[r["fringes"][0] + a, r["fringes"][1] + b],
                    returns=[[v + c for v in stop] for stop in r["returns"]],
                )
                k, w = H["read"](z)
                self.assertLessEqual(k[0] - 1e-13, r["pitch"])
                self.assertGreaterEqual(k[1] + 1e-13, r["pitch"])
                self.assertLessEqual(w[0] - 1e-13, nominal)
                self.assertGreaterEqual(w[1] + 1e-13, nominal)

    def test_source_digest(self):
        with self.assertRaisesRegex(ValueError, "full receipt digest"):
            H["reduce_source"](self.raw)
        self.x["source_sha256"] = "0" * 64
        self.reject("full receipt digest")

    def test_nonzero_gate_before_checksum(self):
        self.g["controls"]["marked"][1]["fringes"][1] += 0.01
        with TemporaryDirectory() as directory:
            path = Path(directory) / "bad.json"
            path.write_text(json.dumps(self.x))
            result = subprocess.run(
                [sys.executable, "-B", "-I", "-O", str(SCRIPT), "--input", str(path)],
                capture_output=True,
            )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"raw probability", result.stderr)


if __name__ == "__main__":
    unittest.main()
