"""Finite records, a zero at spread two, and a stochastic control."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import unittest


READ = run_path(str(Path(__file__).with_name("read.py")))


class HoldTest(unittest.TestCase):
    def test_free_releases(self):
        self.assertEqual(READ["check"](), (32, 624017, 38))

    def test_same_first_lag(self):
        n = READ["N"]
        signs = (1, 1, -1, -1) * (n // 2) + (1, 1)
        first, second = READ["moments"](signs, [2] * (2 * n) + [1, 1])
        self.assertEqual((first, second), (Q(1, 2), 0))
        # Reversible chain with uniform start and switch probability 1/4.
        step = ((Q(3, 4), Q(1, 4)), (Q(1, 4), Q(3, 4)))
        self.assertTrue(all(p > 0 for row in step for p in row))
        self.assertEqual(step[0][0] - step[0][1], first)
        switch = sum(step[0][k] * step[k][1] for k in range(2))
        self.assertEqual(1 - 2 * switch, first**2)
        self.assertGreater(1 - 2 * switch, second)


if __name__ == "__main__":
    unittest.main()
