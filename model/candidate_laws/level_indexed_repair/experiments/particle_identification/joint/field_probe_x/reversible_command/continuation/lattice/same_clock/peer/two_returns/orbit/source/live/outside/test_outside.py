"""Finite checks of the mean calibration, including all three possible loads."""

from itertools import product
from pathlib import Path
from runpy import run_path
import unittest

READ = run_path(str(Path(__file__).with_name("read.py")))


class ClockComparison(unittest.TestCase):
    def test_all_loads_and_rotations(self):
        for a, b in product(range(3), repeat=2):
            scores = []
            for s in (1, 2):
                jumps = []
                for missing in range(4):

                    def u(t):
                        return int(t % 4 != missing)

                    def v(t):
                        return u(t - s)

                    jumps.append(v(1) * (a + u(0) + (1 - v(0)) * (b + u(-1))))
                total = sum(jumps)
                self.assertEqual(total, 3 * a + b + 3)
                self.assertEqual(sorted(jumps), READ["forecast"](total, s))
                self.assertEqual(sum(READ["click"](total, x) for x in jumps), 5 - 2 * s)
                scores.append(sum(x * x for x in jumps))
            self.assertEqual(scores[1] - scores[0], 2 * (b + 1))

    def test_a_measured_block(self):
        # Each command gives the same total on the first placement at t=45.
        self.assertEqual(READ["forecast"](8, 1), [0, 2, 2, 4])
        self.assertEqual(READ["forecast"](8, 2), [0, 1, 2, 5])


if __name__ == "__main__":
    unittest.main()
