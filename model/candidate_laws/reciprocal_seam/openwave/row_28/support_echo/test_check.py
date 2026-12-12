"""Independent trajectory checks in embedding coordinates and flat space."""

import json
from math import acosh, asinh, atanh, cosh, exp, log, sinh, sqrt
import unittest

if __package__:
    from . import check
else:
    import check


def midpoint(pair):
    return sum(map(float, pair)) / 2


class TestSupport(unittest.TestCase):
    def test_replay(self):
        self.assertEqual(
            check.run(), json.loads((check.HERE / "controls.json").read_text())
        )

    def test_de_sitter(self):
        # Unit hyperboloid (-,+,+). The free mirror's tangent at
        # release is (1,0,0). Intersect the emitted ray with its orbit.
        row = check.branch(False)
        x = 1.17
        for _ in range(8):
            x -= (x**5 - x - 1) / (5 * x**4 - 1)
        k = log(x)
        s = 1 / (x**3 - 1) - 1 / (x**4 - 1)
        q = sqrt(1 - s * s)
        self.assertAlmostEqual(k * q, midpoint(row["HT"]), 8)
        for a in [1, 3, 5]:
            # Station and free clocks use different proper units here.
            def station(t):
                return q * sinh(k * t), s, q * cosh(k * t)

            def mirror(t):
                return sinh(t), s * cosh(t), q * cosh(t)

            def gap(t):
                d, r, z = [y - x for x, y in zip(station(a), mirror(t))]
                return d - sqrt(r * r + z * z)

            lo, hi = asinh(station(a)[0]), acosh(1 / s)
            self.assertLess(gap(lo), 0)
            self.assertGreater(gap(hi), 0)
            for _ in range(58):
                mid = (lo + hi) / 2
                if gap(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            d, r, z = mirror(hi)
            b = 2 * atanh(d / z) / k - a
            t, u, v = station(b)
            self.assertAlmostEqual(t - d, sqrt((u - r) ** 2 + (v - z) ** 2), 11)
            low, high = map(float, row["returns"][str(a)])
            self.assertTrue(low < b < high)

    def test_flat(self):
        row = check.branch(True)
        k = midpoint(row["KT"])
        for a in [1, 3, 5]:
            # In units c=1 and inverse acceleration for the lengths,
            # stationary observer in accelerated coordinates follows
            # (sinh(k*t),cosh(k*t)). Mirror is inertial at X=1.
            b = -log(2 - exp(k * a)) / k
            self.assertAlmostEqual(b, midpoint(row["returns"][str(a)]), 6)


if __name__ == "__main__":
    unittest.main()
