"""Independent inversions, held contact and failure tests for the offline replay."""

import json
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from hashlib import sha256
from math import acos, hypot, pi, sin
from pathlib import Path

ROOT = Path(__file__).resolve().parent
API = runpy.run_path(str(ROOT / "headline.py"))
RECORD = json.loads((ROOT / "data" / "wave.json").read_bytes())


class MatterWave(unittest.TestCase):
    def test_saved_output(self):
        stored = json.loads((ROOT / "RECEIPT.json").read_bytes())
        result = API["replay"]()
        self.assertEqual(result, stored["headline"])
        payload = json.dumps(result, sort_keys=True, indent=2) + "\n"
        self.assertEqual(sha256(payload.encode()).hexdigest(), stored["stdout_sha256"])

    def test_first_path_product(self):
        def hop(f):
            w = hypot(pi / 4, (2 * f + 3) / 72)
            return (pi * sin(w) / (4 * w)) ** 2

        for arm in RECORD["arms"]:
            f = arm["field"]
            p, end = hop(f), hop(3 + 4 * f)
            for j, (_, stop, r) in enumerate(arm["echoes"], 1):
                predicted = end**2 * p ** (2 * j - 2) * (1 - p if j < 11 else 1)
                self.assertEqual(stop, 3 * j + 1)
                self.assertAlmostEqual(r / predicted, 1, delta=1e-11)

    def test_rotation_from_trace(self):
        for arm in RECORD["arms"]:
            for trial in arm["measurements"]:
                a, b, c, d = API["axes"](trial["rates"][2:])
                u, v = API["frame"](a, b), API["frame"](c, d)
                tr = sum(
                    API["dot"](v[i], API["cross"](u[i - 2], u[i - 1])) for i in range(3)
                ) / API["det"](u)
                self.assertAlmostEqual(
                    acos((tr - 1) / 2) / 2, trial["omega"], delta=1e-12
                )

    def test_late_sensitivity(self):
        arm = RECORD["arms"][0]
        changed = API["moving"](
            API["energy"](-1)[0], arm["calendar"], -1, 0.1, "skip_link"
        )
        normal = next(x["rates"] for x in arm["measurements"] if x["launch"] == 0.1)
        self.assertAlmostEqual(normal[5][1], 0.1595645654, delta=1e-10)
        self.assertAlmostEqual(changed[5][1], 0.1292303658, delta=1e-10)
        for old, new in zip(normal[:5], changed[:5], strict=True):
            for x, y in zip(old, new, strict=True):
                self.assertAlmostEqual(x, y, delta=1e-12)

    def test_cli_rejects_altered_measurements(self):
        # Change one input at a time on disposable copies. Assert the particular
        # failed gate too, to reject spurious failures such as missing imports.
        cases = (
            (("registration", "opening_counts", 6, 2), 9, "path registration"),
            (("neutral", 0), 0.4, "neutral calibration"),
            (("arms", 1, "sharp", 1), 0.09, "sharp calibrations"),
            (("arms", 1, "echoes", 10, 1), 31, "return dates"),
            (("arms", 0, "echoes", 10, 2), 0.00001, "joint echo"),
            (
                ("arms", 0, "measurements", 5, "rates", 5, 1),
                0.1292303658,
                "moving probabilities",
            ),
            (("arms", 0, "measurements", 1, "k"), -0.025, "detector inversion"),
            (
                ("arms", 1, "measurements", 8, "squared_relative"),
                0,
                "detector inversion",
            ),
            (("arms", 1, "marked", 1, 1), 0.8, "control probabilities"),
        )
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp) / "headline.py"
            shutil.copyfile(ROOT / "headline.py", script)
            folder = Path(tmp) / "data"
            shutil.copytree(ROOT / "data", folder)
            for path, value, reason in cases:
                with self.subTest(path=path):
                    copy = row = json.loads((ROOT / "data" / "wave.json").read_bytes())
                    for k in path[:-1]:
                        row = row[k]
                    row[path[-1]] = value
                    (folder / "wave.json").write_text(json.dumps(copy))
                    result = subprocess.run(
                        [sys.executable, "-I", "-B", "-O", str(script)],
                        check=False,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("ValueError: " + reason, result.stderr)


if __name__ == "__main__":
    unittest.main()
