"""Geodesic, timing and identification controls for the four-echo reader."""

from itertools import product
import unittest

from mpmath import iv, mp

from .read import DATA, recover, predict, score, reduce_records, synthetic


class SkyRadar(unittest.TestCase):
    def setUp(self):
        # Match read.py even when other experiments were imported later.
        self.addCleanup(setattr, mp, "dps", mp.dps)
        self.addCleanup(setattr, iv, "dps", iv.dps)
        mp.dps, iv.dps = 50, 36

    def test_nonradial(self):
        # Different timelike two-plane with nonorthogonal spatial coefficients.
        # Build each null pair directly from its central projection. Verify the
        # Minkowski cone conditions without calling the seed generator.
        for h in (mp.mpf("0.09"), mp.mpf("0.7"), mp.mpf("1.4")):
            radii = []
            for j in range(5):
                t, u = mp.sinh(h * j), mp.cosh(h * j)
                x, y = (t + u) / 512, (2 * t + u) / 512
                c = mp.sqrt(1 + x * x + y * y)
                delta = mp.acosh(c) / h
                for sign in (-1, 1):
                    angle = h * (j + sign * delta)
                    null = (u - c * mp.cosh(angle)) ** 2 + x * x + y * y
                    null -= (t - c * mp.sinh(angle)) ** 2
                    self.assertLess(abs(null), mp.mpf("1e-40"))
                radii.append(delta)
            fitted = recover(radii[:4])
            self.assertLess(abs(fitted - h), mp.mpf("1e-35"))
            self.assertLess(abs(predict(radii[:4], fitted) - radii[4]), mp.mpf("1e-35"))

    def test_derivative_and_scope(self):
        xs = list(map(mp.mpf, ("0.08", "0.09", "0.1", "0.5")))
        scores = [score(xs, mp.mpf(i) / 4) for i in range(40)]
        self.assertTrue(all(a > b for a, b in zip(scores, scores[1:])))
        with self.assertRaises(ValueError):
            recover(xs, step=0.99)
        with self.assertRaises(ValueError):
            recover([1, 1, 1, 1], step=5)
        with self.assertRaises(ValueError):
            recover([0.1, 0.2, 0.3, 0.31])

    def test_interval_corners(self):
        # Distinct durations and gaps. Maximize inverse-sinh range slack at
        # all 64 timestamp vertices, independently of the analytic derivative.
        dates = [1, 2, 4, 6, 10, 13]
        for h in (mp.mpf("0.04"), mp.mpf("1.2")):

            def excess(signs):
                endpoints = [a + mp.mpf(i) / 30 for a, i in zip(dates, signs)]
                t = [(a + b) / 2 for a, b in zip(endpoints[::2], endpoints[1::2])]
                x = [(b - a) / 2 for a, b in zip(endpoints[::2], endpoints[1::2])]
                g = mp.matrix([[mp.exp(h * t[j]), mp.exp(-h * t[j])] for j in (0, 2)])
                p, q = mp.lu_solve(g, [mp.sinh(h * x[0]), mp.sinh(h * x[2])])
                return mp.asinh(p * mp.exp(h * t[1]) + q * mp.exp(-h * t[1])) / h - x[1]

            best = max(product((-1, 1), repeat=6), key=excess)
            self.assertEqual(best, (-1, 1, 1, -1, -1, 1))

    def test_control_and_receipt(self):
        self.assertEqual(synthetic()["flat"]["rate"], 0)
        with self.assertRaises(ValueError):
            reduce_records(DATA.read_bytes() + b" ")
