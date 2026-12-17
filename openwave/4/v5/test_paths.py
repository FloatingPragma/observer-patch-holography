"""Offline controls for the twelve longer paths."""

import runpy
import unittest
from pathlib import Path

root = Path(__file__).resolve().parent
api = runpy.run_path(str(root / "check_paths.py"))


class LocalReplay(unittest.TestCase):
    def setUp(self):
        self.sites, self.data = api["load"](root / "data")
        self.case = self.sites["cases"][0]
        self.bank = self.data["paths"][0]["banks"][0]

    def check(self):
        return api["replay"](self.sites, self.data)

    def test_no_ages(self):
        for path in self.data["paths"]:
            for bank in path["banks"]:
                del bank["unmasked_start"]
        self.assertEqual(self.check()["resolved"], 296)

    def test_open_exit(self):
        self.case["ext"]["L"][0] = 1
        with self.assertRaises(ValueError):
            self.check()

    def test_changed_appointment(self):
        self.case["slots"][0][0] += 1
        with self.assertRaises(ValueError):
            self.check()

    def test_copy_substitution(self):
        self.bank["early"] = self.bank["copied"]
        with self.assertRaises(ValueError):
            self.check()

    def test_false_forecast(self):
        self.bank["predicted_billionths"][0][1] += 1000
        with self.assertRaises(ValueError):
            self.check()

    def test_missing_remote_result(self):
        self.bank["held"][0].pop()
        with self.assertRaises(ValueError):
            self.check()

    def test_wrong_remote_result(self):
        self.bank["held"][0] = [0, 0, self.data["copies_per_setting"]]
        with self.assertRaises(ValueError):
            self.check()


if __name__ == "__main__":
    unittest.main()
