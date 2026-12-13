"""Offline positive and adversarial tests for the OW-13 receipt checker."""

import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).with_name("headline.py").resolve()
H = runpy.run_path(str(SCRIPT))


class Replay(unittest.TestCase):
    def setUp(self):
        self.docs = H["load"]()

    def reject(self, why):
        with self.assertRaisesRegex(ValueError, why):
            H["replay"](self.docs)

    def test_cli(self):
        output = subprocess.check_output([sys.executable, "-I", "-B", str(SCRIPT)])
        self.assertEqual(json.loads(output), H["replay"](self.docs))
        self.assertEqual(self.docs, H["load"]())

    def test_digest(self):
        with TemporaryDirectory() as folder:
            for filename in H["DATA"].glob("*.json"):
                (Path(folder) / filename.name).write_bytes(filename.read_bytes())
            path = Path(folder) / "steady_end.json"
            path.write_bytes(path.read_bytes() + b" ")
            cmd = [sys.executable, "-I", "-B", "-O", str(SCRIPT), "--data", folder]
            out = subprocess.run(cmd, capture_output=True)
        self.assertNotEqual(out.returncode, 0)
        self.assertIn(b"end digest", out.stderr)

    def test_stop_order(self):
        self.docs["pair"]["layers"].reverse()
        self.reject("common release")

    def test_unresolved_phase(self):
        self.docs["floor"]["weights"].reverse()
        self.reject("phase averaging")

    def test_other_line(self):
        self.docs["floor"]["duration"][4] = 4_105_000_000
        self.reject("four below")

    def test_large_split(self):
        self.docs["floor"]["determinant"][0][6] = 950_000_000
        self.reject("joined split")

    def test_coherence(self):
        self.docs["pair"]["tags"][1]["even"][2] = 900_000_000
        self.reject("three even signs")

    def test_companion(self):
        self.docs["charge"]["stops"][2]["N"]["passed"] = [0] * 4
        self.reject("both charges")

    def test_false_transfer(self):
        division = self.docs["bridge"]["divisions"][1]
        division["joined"] = division["isolated"]
        self.reject("bridge action")

    def test_split_control(self):
        self.docs["end"]["limits"][11]["neutral"] = 0.15
        self.reject("recent neutral split")


if __name__ == "__main__":
    unittest.main()
