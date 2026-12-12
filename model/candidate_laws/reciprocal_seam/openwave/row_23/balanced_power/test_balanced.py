"""Reproduction and controls on the complete balanced comparison."""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling modules are imported by bare name
import check  # noqa: E402


class Balanced(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(check.SOURCE.read_text())
        self.receipt = json.loads((check.HERE / "returns.json").read_text())

    def test_replay(self):
        result = check.result()
        self.assertEqual(result, json.loads((check.HERE / "check.json").read_text()))
        a, b = result["balanced"]
        for x in (a, b):
            last = x["positions"][2]["power"]
            self.assertGreater(last[3], last[2])
        self.assertGreater(a["pooled"]["power"][2], 0.5)
        self.assertLess(b["pooled"]["power"][2], 0.5)
        self.assertEqual(a["pooled"]["loss"], b["pooled"]["loss"])
        self.assertEqual(result["changed_return"]["never_below_half"], 68)

    def test_wrong_compensator(self):
        self.data["banks"][0]["compensators"][0] = self.data["banks"][1][
            "compensators"
        ][0]
        with self.assertRaises(AssertionError):
            check.physical(self.data, self.receipt)

    def test_unrecorded_mark(self):
        row = self.receipt["trials"][-1]
        row["coherent"] = row["marked"]
        with self.assertRaises(AssertionError):
            check.physical(self.data, self.receipt)

    def test_gain(self):
        for phase in self.receipt["trials"][0]["coherent"]["work_by_band"]:
            for channel in phase:
                channel[-1] = round(channel[-1] * 0.8)
        with self.assertRaises(AssertionError):
            check.physical(self.data, self.receipt)

    def test_permuted_channels(self):
        values = self.receipt["trials"][1]["coherent"]["work_by_band"]
        for phase in values:
            phase[0][-1] -= 200000
            phase[1][-1] += 100000
            phase[2][-1] += 100000
        with self.assertRaises(AssertionError):
            check.physical(self.data, self.receipt)


if __name__ == "__main__":
    unittest.main()
