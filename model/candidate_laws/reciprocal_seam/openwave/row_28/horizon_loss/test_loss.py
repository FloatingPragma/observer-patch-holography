"""Arithmetic controls independent of the series and source calibration."""

from fractions import Fraction as Q
import json
from math import log, prod
import unittest

if __package__:
    from .check import HERE, SOURCE, bends, control, infer, result, solve
else:
    from check import HERE, SOURCE, bends, control, infer, result, solve


class Horizon(unittest.TestCase):
    def test_direct_mixed_letters(self):
        rows = json.loads((SOURCE / "modular/readings.json").read_text())["rows"]
        observed = result()["loss_nats"]

        def joint(t):
            total = 0.0
            for u, v in zip(rows["ordinary"]["joint"], rows["odd"]["joint"]):
                p = [(1 - t) * a + t * b for a, b in zip(u, v)]
                for block in (p[:3], p[3:]):
                    total += sum(x * log(sum(block) / x) for x in block)
            return total

        for j in range(1, 4):
            d = joint(0) - joint(j / 4)
            self.assertLess(observed[j][0], d)
            self.assertGreater(observed[j][1], d)

    def test_exact_mass_inversion(self):
        for k in (Q(4, 5), Q(9, 10), Q(99, 100)):
            # r2/r1=k, m2/m1=2. Vary absolute entropy and source scales.
            x = (2 - k) / (2 - k**3)
            self.assertTrue(Q(1, 3) < k * k * x < x < 1)
            for s in (Q(1, 7), Q(123), Q(10**122)):
                a, b = s * (1 - x), s * (1 - k * k * x)
                self.assertEqual(infer((a, a), (b, b)), (s, s))

    def test_offset_and_gain(self):
        lo, hi = control()
        for third in (lo, hi):
            d = [Q(0), Q(171), Q(380), third]
            for offset, gain in [(Q(0), Q(1)), (Q(6), Q(1, 7))]:
                x = [offset + gain * i for i in d]
                left, right = bends([(a, a) for a in x])
                self.assertLess(right[1], left[0])

    def test_adverse_mass_error(self):
        d = [Q(0), Q(135236, 10**6), Q(351320, 10**6), Q(682407, 10**6)]
        coeff = [1 / prod(a - b for b in d if a != b) for a in d]
        value = sum(j * w for j, w in enumerate(coeff))
        self.assertGreater(value, sum(abs(w) for w in coeff) / 20)
        self.assertLess(value, 6 * sum(abs(w) for w in coeff) / 100)

    def test_linear_reader(self):
        bars = [(Q(j), Q(j)) for j in range(4)]
        self.assertEqual(bends(bars), [(Q(0), Q(0)), (Q(0), Q(0))])
        with self.assertRaises(AssertionError):
            infer(bars[1], bars[2])

    def test_unknown_background(self):
        for r in (Q(63), Q(94)):
            for scale in (Q(1, 7), Q(17)):
                x = [r - i for i in range(5)]
                m = [u * (10**4 - u * u) for u in x]
                points = [
                    (scale * (r * r - u * u), (v - m[0]) / 5) for u, v in zip(x, m)
                ]
                self.assertEqual(solve(points[1:]), (scale * 10**4) ** 2)
        with self.assertRaises(ValueError):
            solve([(Q(i), Q(i)) for i in range(1, 5)])

    def test_receipt(self):
        self.assertEqual(result(), json.loads((HERE / "readings.json").read_text()))


if __name__ == "__main__":
    unittest.main()
