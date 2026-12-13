"""Check the receipt and reject changes to each headline measurement."""

import json
from pathlib import Path
import runpy
import unittest

ROOT = Path(__file__).resolve().parent
REPLAY = runpy.run_path(str(ROOT / "headline.py"))["replay"]


class Evidence(unittest.TestCase):
    def setUp(self):
        self.a, self.b = (
            json.loads((ROOT / "data" / k).read_bytes())
            for k in ("local.json", "read.json")
        )

    def test_output(self):
        expected = json.loads((ROOT / "RECEIPT.json").read_bytes())["headline"]
        self.assertEqual(REPLAY(self.a, self.b), expected)

    def test_marks(self):
        for field in ("equal", "apart"):
            r = self.a["comparison"][0]
            r[field] += 0.01
            with self.assertRaises(AssertionError):
                REPLAY(self.a, self.b)
            r[field] -= 0.01

    def test_one_interfering_window(self):
        import numpy as np

        gate = runpy.run_path(str(ROOT / "headline.py"))["window_extrema"]
        live = np.full((1027, 3), 0.24)
        whole = np.zeros_like(live)
        whole[257, 1] = 0.5
        with self.assertRaisesRegex(ValueError, "interference"):
            gate(live, whole)

    def test_missing(self):
        self.a["rows"].pop()
        with self.assertRaises(ValueError):
            REPLAY(self.a, self.b)

    def test_bad_position(self):
        self.a["rows"][0]["settings"]["ZZZ"] = [1] + [0] * 7
        with self.assertRaises(AssertionError):
            REPLAY(self.a, self.b)

    def test_copy(self):
        self.b["comparisons"][0]["copy_Z_X"][1] = 1
        with self.assertRaises(AssertionError):
            REPLAY(self.a, self.b)

    def test_basis(self):
        self.a["rows"][3]["settings"]["XXY"].reverse()
        self.a["rows"][3]["settings"]["XXY"][0] += 0.1
        with self.assertRaises(AssertionError):
            REPLAY(self.a, self.b)


if __name__ == "__main__":
    unittest.main()
