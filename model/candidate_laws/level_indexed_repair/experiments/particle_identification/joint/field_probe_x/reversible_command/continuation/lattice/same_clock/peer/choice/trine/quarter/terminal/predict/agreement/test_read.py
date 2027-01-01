"""Regression tests for the terminal interval and the additional junction reading."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class TerminalAgreement(unittest.TestCase):
    def test_archive_and_support_control(self):
        results = R["check"]()
        self.assertEqual([(j, t) for j, t, _ in results],
                         [(1028, 1024), (32674306, 32674308), (32674306, 32674308)])
        for _, _, (plus, minus) in results:
            self.assertEqual(plus, ((0, F(1, 32)), (
                (F(7, 16), 0), (F(1, 2), F(1, 64)), (F(9, 16), F(1, 32)))))
            self.assertEqual(minus, ((F(7, 32), F(1, 4)), (
                (F(9, 16), F(1, 4)), (F(1, 2), F(15, 64)), (F(7, 16), F(7, 32)))))

    def test_refuse_inconsistent_or_incomplete_readings(self):
        with self.assertRaises(AssertionError):
            R["forecast"](-F(7, 8), F(10, 16))
        with self.assertRaises(AssertionError):
            R["infer"]({})
        with self.assertRaises(AssertionError):
            R["infer"]({s: Counter({(1, 1, 1): 1}) for s in R["SIX"]})

    def test_turned_question_is_necessary(self):
        rows = {k: Counter({(1, 1, 1): 1}) for k in R["MENU"]}
        self.assertEqual(R["four_setting_probability"](rows), 1)
        del rows[1, 1]
        with self.assertRaises(AssertionError):
            R["four_setting_probability"](rows)

    def test_read_by_port(self):
        ports = R["PORTS"][1028]
        for prefix in ("2b3d382c", "3d2b382c"):
            self.assertEqual(R["signs"](bytes.fromhex(prefix), ports), (-1, 1, 1))
        with self.assertRaises(AssertionError):
            R["signs"](bytes.fromhex("2b3b382c"), ports)


if __name__ == "__main__":
    unittest.main()
