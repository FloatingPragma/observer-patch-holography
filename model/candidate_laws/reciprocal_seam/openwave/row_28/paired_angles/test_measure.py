import json
from fractions import Fraction as F
from math import asin, cos, exp, sin, sqrt, tan
import unittest

from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_28.paired_angles import (
    measure as m,
)


class Oblique(unittest.TestCase):
    def test_replay(self):
        actual = m.compare()
        self.assertEqual(json.loads((m.HERE / "record.json").read_bytes()), actual)
        self.assertEqual(actual["counts"]["at_least_992_thousandths"], 0)
        self.assertEqual(
            actual["examples"]["outer_50"]["expanded_thousandths"], [559, 851]
        )
        self.assertEqual(
            actual["examples"]["outer_89"]["expanded_thousandths"], [157, 203]
        )

    def test_angular_control(self):
        # tan(launch) = sqrt(3), cos(opening) = cos(exit) = 13/14.
        angles = (1, 1), (13, 3), (13, 3)
        self.assertGreater(m.defect(*angles), 0)
        for q, sign in [(F(9, 13), 0), (F(8, 13), 1), (F(10, 13), -1)]:
            self.assertEqual(m.compare_q(*angles, q**2), sign)
        self.assertEqual(m.defect((1, 1), (13, 3), (11, 5)), 0)

    def test_direct_flights(self):
        # Independent null first integrals in r. Include u below 1/2.
        for a in [0.3, 0.8]:
            b = 1
            u = a / b

            def one(_):
                return 1

            def vac(r):
                return sqrt(1 - 0.3 * r * r)

            def angle(r):
                return sqrt(1 - 0.3 * r * r + 0.04 * r**4)

            def both(r):
                return exp(0.05 * r * r)

            for q, U, rigid in [
                (one, one, True),
                (vac, vac, True),
                (angle, angle, False),
                (both, one, False),
            ]:
                G = a * quad(lambda r: q(r) / U(r) / r**2, a, b)[0] / (1 - u)
                Q = q(a) / G
                openings = []
                for alpha in [0.3, 0.65]:
                    impact = a * sin(alpha) / q(a)

                    def ray(r):
                        v = impact * q(r) / r
                        return v / (r * U(r) * sqrt(1 - v * v))

                    phi = quad(ray, a, b)[0]
                    beta = asin(impact * q(b) / b)
                    lo = tan(alpha) * (cos(phi) - u) / sin(phi)
                    hi = sqrt((1 - u * u) / (1 - (sin(beta) / sin(alpha)) ** 2))
                    if rigid:
                        self.assertAlmostEqual(lo, Q, places=11)
                        self.assertAlmostEqual(hi, Q, places=11)
                    else:
                        self.assertLess(lo, Q)
                        self.assertLess(Q, hi)
                    openings.append(lo)
                if not rigid:
                    self.assertLess(openings[1], openings[0])


if __name__ == "__main__":
    unittest.main()
