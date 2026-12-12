"""Independent checks on the strict pair and its first field comparison."""

from fractions import Fraction as F
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.pattern_anchor import pattern


class PatternTest(unittest.TestCase):
    def test_exact_gap(self):
        cases = list(pattern.predictions())
        self.assertEqual([x[1] for x in cases], [2, 2, 2, F(1, 2), F(3, 2)])
        self.assertTrue(all((a, b) == (-1, 1) for _, _, a, b, _ in cases))
        # Strict separation before taking a square root or exponential.
        self.assertGreater(pattern.bounds_squared(F(2))[0],
                           pattern.bounds_squared(F(1, 2))[1])
        self.assertGreater(cases[3][-1][0] - cases[0][-1][1], .00079)
        self.assertEqual(pattern.bounds_squared(F(0)), (0, 0))

    def test_mode_rotation(self):
        # Check the one-step characteristic function by an independent
        # displaced-mode overlap, including limiting endpoint lambda=9.
        for lam in (.03, .5, 1, 3, 6, 8, 9):
            theta = 2*np.arcsin(np.sqrt(lam)/6)
            omega = 3*np.sin(theta)
            displacement = 3/np.sqrt(36*omega)
            overlap = np.exp(-abs(displacement*(np.exp(-1j*theta)-1))**2/2)
            f = np.sqrt(lam/(1-lam/36))
            self.assertAlmostEqual(overlap, np.exp(-f/72), places=14)
