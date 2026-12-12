"""Check the opposing-line solution against a separate present-rate quadratic."""

import json
import math
from fractions import Fraction as Q
import unittest

from . import two_lines as t


def inverse_quadratic(u, v):
    # In this independent check both inputs retain their observed signs.
    x, y = map(float, (t.X, t.Y))
    a, b = u / float(t.S), v / float(t.S)

    def polynomial(z, q):
        return [
            (z * z - 1) / (z**3 - 1),
            -2 * z * z * q / (z**3 - 1),
            z * z * q * q / (z**3 - 1),
        ]

    A, B, C = [i - j for i, j in zip(polynomial(x, a), polynomial(y, b), strict=True)]
    j = (-B + math.sqrt(B**2 - 4 * A * C)) / (2 * A)
    assert j > a
    dust = (y**2 * (j - b) ** 2 - j * j) / (y**3 - 1)
    assert 0 < dust < j * j
    return math.sqrt(j * j - dust)


class Spectra(unittest.TestCase):
    def test_replay(self):
        saved = json.loads((t.HERE / "drifts.json").read_text())
        self.assertEqual(saved, t.result())

    def test_cover(self):
        for p, q in [
            ("2.5", "4.8"),
            ("0.1", "10"),
            ("10", "0.1"),
            ("1", "1"),
            ("10", "10"),
        ]:
            a, b = t.invert(Q(p), Q(q))
            self.assertAlmostEqual(
                float(a), inverse_quadratic(float(p), -float(q)), places=9
            )
            self.assertGreaterEqual(b, a)

    def test_robust(self):
        p, q = Q("2.51"), Q("4.78")
        eps = Q("0.03")
        low, high = t.box(p, q, eps)
        for i in range(-2, 3):
            for j in range(-2, 3):
                a, b = t.invert(p + eps * i / 2, q + eps * j / 2)
                self.assertTrue(low <= a <= b <= high)

    def test_bad_sign_and_offset(self):
        with self.assertRaises(ValueError):
            t.invert(Q(2), Q(-4))
        with self.assertRaises(ValueError):
            t.box(Q(1), Q(2), Q(1))
        a, b = t.invert(Q("2.51"), Q("4.78"))
        c, d = t.invert(Q("2.61"), Q("4.68"))
        self.assertGreater(c, b)

    def test_single_is_ambiguous(self):
        target = Q("2.5117260092")
        lo, hi = t.single_witness(Q(41), target)
        self.assertLess(hi, 0.3)
        for m in [lo, hi]:
            v = t.shape(t.X, Q(str(m)) / (1 - Q(str(m))))[0]
            self.assertAlmostEqual(float(v * 41), float(target), places=6)

    def test_alternate_history(self):
        w = t.evolving(t.at_density(t.P)[0])
        self.assertLess(w["forecast_constant"][1], w["measured_control"][0])
        self.assertLess(w["apparent_rate"][1], 36)


if __name__ == "__main__":
    unittest.main()
