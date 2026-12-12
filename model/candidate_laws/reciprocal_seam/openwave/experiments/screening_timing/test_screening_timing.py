"""Small positive checks and falsifiers for the signed-work comparison."""

import json
import unittest

import numpy as np

from .bank import HERE, SCALE
from .compare import decode, report, score


def data():
    return json.loads((HERE / "records.json").read_bytes())


class Timing(unittest.TestCase):
    def test_replay(self):
        observed = report()
        self.assertEqual(observed, json.loads((HERE / "comparison.json").read_bytes()))
        self.assertEqual(len(observed["results"]), 12)
        for r in observed["results"]:
            for y in [r["removed"], *r["finite"]]:
                self.assertTrue(np.all(np.diff(y) < 0))
                self.assertGreater(min(abs(x - y[0] / 2) for x in y[1:]), 0.01)
                expected = 3 if r["divisor"] == 18 and not r["turn"] else 2
                self.assertEqual(np.flatnonzero(np.array(y) <= y[0] / 2)[0], expected)

    def test_clock_exchange(self):
        bank = data()
        ref = bank["reference"]
        ref["18"], ref["36"] = ref["36"], ref["18"]
        with self.assertRaises(AssertionError):
            decode(bank)

    def test_held_route_cannot_hide(self):
        bank = data()
        held = bank["inputs"]["arms"].index(6)
        bank["trials"][0]["driven"][held][0] += SCALE // 10**6
        with self.assertRaises(AssertionError):
            decode(bank)

    def test_parked_calibration(self):
        bank = data()
        bank["trials"][0]["parked"][0][0] += SCALE // 10**6
        with self.assertRaises(AssertionError):
            decode(bank)

    def test_wrong_drive_at_right_clock(self):
        bank = data()
        for trial in bank["trials"]:
            trial["divisor"] = 54 - trial["divisor"]
        measured = decode(bank)
        with self.assertRaises(AssertionError):
            score(measured)
