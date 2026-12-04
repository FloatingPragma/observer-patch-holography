"""Independent translation and time-offset controls for the same-speed wave pair."""

import cmath
from fractions import Fraction
import math
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_29 import paired_wavefront as study


class PairedWavefrontTest(unittest.TestCase):
    def test_axial_alias_is_resolved_by_a_single_held_translation(self):
        for u, v in ((0, 0), (1, 0), (0, -6), (0, 1)):
            phases = []
            for mode in (1, 2):
                a, b = study.character((u, v), mode)
                expected = cmath.exp(1j*math.pi*(u + mode*v/3))
                self.assertAlmostEqual(complex(a, math.sqrt(3)*b), expected)
                phases.append((a, b))
            self.assertEqual(phases[0] == phases[1], v != 1)

    def test_group_velocities_against_differences_of_the_temporal_eigenphase(self):
        def phase(p, q):
            eigenvalue = 6 - 2*math.cos(p) - 2*math.cos(q) - 2*math.cos(p-q)
            return math.acos(1 - eigenvalue/18)
        speed_squared = Fraction(study.folded_spectrum()["positive_frequency_axial_group_speed_squared_in_chart_units"])
        delta = 1e-5
        p = math.pi
        for q in (p/3, 2*p/3):
            dx = (phase(p+delta, q) - phase(p-delta, q))/(2*delta)
            dy = (phase(p, q+delta) - phase(p, q-delta))/(2*delta)
            self.assertGreater(dx, 0)
            self.assertAlmostEqual(dx**2, float(speed_squared), places=10)
            self.assertAlmostEqual(dy, 0, places=10)

    def test_time_reversal_changes_the_delayed_quadrature(self):
        for a, b in zip(study.response(6, 1), study.response(6, -1), strict=True):
            self.assertEqual(a, (b[0], -b[1]))
        initial, following = list(study.response(2, 1))
        self.assertNotEqual(initial[0]*following[1] - initial[1]*following[0], 0)
        c, s = Fraction(5, 9), math.sqrt(56)/9
        z = complex(float(following[0]/initial[0]), math.sqrt(3)*float(following[1]/initial[0]))
        opposite = abs(z-complex(c, s))/abs(z-complex(c, -s))
        self.assertGreater(opposite, 0)
        self.assertLess(opposite, 1/670)
