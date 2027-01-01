"""Full replay and limits of the two-sample criterion."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import unittest


READER = run_path(str(Path(__file__).with_name("read.py")))


class Support(unittest.TestCase):
    def test_records_and_rotations(self):
        self.assertEqual(READER["check"](), (96, 64, (0, 0, 0, 1, 2, 1, 0, 0)))

    def test_other_permutation(self):
        # Both stationary positions agree, but the two zeros have equal parity.
        bits = (0, 1, 0, 1, 1, 1, 1, 1)
        self.assertEqual(READER["failures"](bits), 0)
        row = READER["means"](bits)
        self.assertEqual(row[5:7], (-F(3, 4), F(1, 4)))
        self.assertFalse(READER["fits"](row))

    def test_touching_intervals_have_no_shared_step(self):
        for i in range(8):
            self.assertEqual(READER["overlap"](i, i + 3), 0)
            self.assertEqual(READER["overlap"](i, i - 2), 1)


if __name__ == "__main__":
    unittest.main()
