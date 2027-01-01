"""Exact rational timing thresholds for the paired moves."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import unittest


class EchoClockTest(unittest.TestCase):
    def test_two_placements(self):
        check = run_path(str(Path(__file__).with_name("read.py")))["check"]
        count, early, late, limit = check()
        self.assertEqual((count, early, late), (120134, Q(3, 7), Q(23, 42)))
        self.assertEqual(early + 2 * limit, Q(1, 2))
        self.assertGreater(late, Q(1, 2))


if __name__ == "__main__":
    unittest.main()
