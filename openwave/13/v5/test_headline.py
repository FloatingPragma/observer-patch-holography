"""Independent calibrations and failure checks on temporary copies only."""

import hashlib
import json
import math
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROGRAM = HERE / "headline.py"
API = runpy.run_path(str(PROGRAM))


def run(file):
    return subprocess.run(
        [sys.executable, "-I", "-B", "-O", str(file)],
        check=False,
        capture_output=True,
        timeout=60,
    )


class Replay(unittest.TestCase):
    def test_released(self):
        saved = json.loads((HERE / "RECEIPT.json").read_text())
        out = run(PROGRAM)
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertEqual(hashlib.sha256(out.stdout).hexdigest(), saved["stdout_sha256"])
        self.assertEqual(json.loads(out.stdout), saved["headline"])

    def test_charged_pair_and_wait(self):
        step = API["step"]
        for pair, weight in [((1, 2), 0.5), ((1, 5), None)]:
            a, b = pair
            y = step({pair: 1}, [0])
            q = API["Q"]
            g = math.pi / 4
            detuning = (q[b] ** 2 - q[a] ** 2) / 216
            w = math.hypot(g, detuning)
            wanted = (g * math.sin(w) / w) ** 2 if weight is None else weight
            self.assertAlmostEqual(abs(y[b, a]) ** 2, wanted, places=14)
            self.assertAlmostEqual(abs(y[a, b]) ** 2, 1 - wanted, places=14)
        # Idle electric cuts change the phase also on an equal-label active contact.
        wait = step({(1, 1, 1, 5): 1}, [0])
        self.assertAlmostEqual(wait[1, 1, 1, 5].imag, -math.sin(14 / 108), places=14)

    def test_tomography_sign(self):
        # Diagonal 1/2 with imaginary off-diagonal i/5 gives rate 3/10 on (1,i).
        rates = [50_000_000] * 16
        rates[5] = 30_000_000
        h = API["hermitian"](rates)
        self.assertEqual(h[0][1], (0, 40_000_000))
        self.assertEqual(h[1][0], (0, -40_000_000))
        with self.assertRaisesRegex(ValueError, "terminal bound"):
            API["strict_minors"](h, 2, 60_000_000, 1)  # exact zero minor

    def test_mutations(self):
        cases = [
            ("guide", ("records", 0, "entry"), 0, "origin record"),
            ("ruler", ("counts", 3, 1), 4000, "receipt chart"),
            (
                "ruler",
                ("ten", "trials", 0, "results", 0, "response_first"),
                8,
                "echo date",
            ),
            ("lines", ("stops", 0, "even", 5), 0, "terminal bound"),
            ("lines", ("stops", 2, "same", 1), 0, "terminal bound"),
            ("lines", ("stops", 3, "split", 0), 80_000_000, "terminal bound"),
            ("lines", ("price", 0), 300_000_000, "price transfer"),
            ("steady_end", ("earlier",), 0, "calibration pins"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copyfile(PROGRAM, root / PROGRAM.name)
            shutil.copytree(HERE / "data", root / "data")
            for name, keys, bad, why in cases:
                path = root / "data" / (name + ".json")
                original = path.read_bytes()
                doc = json.loads(original)
                field = doc
                for k in keys[:-1]:
                    field = field[k]
                field[keys[-1]] = bad
                path.write_text(json.dumps(doc))
                result = run(root / PROGRAM.name)
                path.write_bytes(original)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("ValueError: " + why, result.stderr.decode())


if __name__ == "__main__":
    unittest.main()
