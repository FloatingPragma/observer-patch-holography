"""Independent field propagation and checks of the Level 202 delivery response."""

import unittest
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import registered_inertia as scale


def oscillator(spectrum, tau, wait, kick, translated, pair):
    """Truncate each c5 oscillator at 18 levels, exchange in the absolute field frame."""
    g, a, angle = spectrum
    indices = [pair, pair+3]
    x = np.diag(np.sqrt(np.arange(1, 18)), -1)
    drive = x-x.T

    def shift(state, z):
        return expm(z[0]*drive) @ state @ expm(z[1]*drive).T

    def exchange(left, right):
        d = a[pair+3]-a[pair]
        c, s = cos(tau/2), 1j*sin(tau/2)
        return c*left+s*shift(right, -d), c*right+s*shift(left, d)

    vacuum = np.zeros((18, 18))
    vacuum[0, 0] = 1/sqrt(2)
    u, v = [shift(vacuum, a[i]) if translated else vacuum for i in indices]
    u, v = exchange(u, v*np.exp(1j*kick))
    if wait is not None:
        numbers = np.arange(18)
        rate = np.add.outer(angle[0]*numbers, angle[1]*numbers)
        u, v = [w*np.exp(-1j*wait*(rate+scale.clock.H*g[i]))
                for w, i in zip((u, v), indices, strict=True)]
        u, v = exchange(u, v)
    return np.array([np.linalg.norm(w)**2 for w in (u, v)])


class RegisteredInertia(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lower, cls.upper, cls.ops = scale.aperture()
        cls.bank = scale.run()

    def test_gauss_and_clock(self):
        data, _, e, boundary, *_ = scale.clock.source()
        incidence = np.zeros((10, 11))
        for k, (i, j) in enumerate(data["links"]):
            incidence[i, k], incidence[j, k] = 1, -1
        z = np.linalg.solve(boundary.T @ boundary, boundary.T @ e.T)
        projected = e - z.T @ boundary.T
        np.testing.assert_allclose(projected @ incidence.T, e @ incidence.T, atol=1e-13)
        np.testing.assert_allclose(projected @ boundary, 0, atol=1e-13)
        g, a, _ = self.lower
        np.testing.assert_allclose(g, (projected**2).sum(axis=1)/36, atol=1e-13)
        np.testing.assert_allclose(140*(g[3:]-g[:3]), [5, 11, -13], atol=1e-13)
        np.testing.assert_array_equal(self.upper[1][:3], self.upper[1][3:])
        self.assertGreater(np.linalg.norm(a[3:]-a[:3]), 0)

    def test_two_oscillators(self):
        for translated in (False, True):
            for tau, wait in ((pi/2, None), (1/3, 1), (pi/2, 1), (.6, 3)):
                for kick in (-scale.KICK, scale.KICK):
                    expected = np.column_stack([
                        oscillator(self.lower, tau, wait, kick, translated, j)
                        for j in range(3)
                    ])
                    observed = scale.flight(self.lower, tau, wait, kick, translated)
                    np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-12)

    def test_labels_and_pilots(self):
        for tau, wait in scale.PULSES:
            p = scale.flight(self.lower, tau, wait, scale.KICK)
            expected = p.mean(axis=1)
            for tag in scale.clock.TAGS.T:
                np.testing.assert_allclose(p @ abs(tag)**2, expected, atol=1e-13)
            for row in scale.registered(self.ops, p):
                np.testing.assert_allclose(3*row, expected, atol=1e-13)

    def test_delayed_contrast(self):
        g, a, theta = self.lower
        w = (a[3:]-a[:3])**2
        f = np.exp(-w.sum(axis=1)/2)
        for n in (0, 1, 3, 36):
            d = np.exp(-2*w @ (1-np.cos(n*theta)))
            gap = np.cos(n*scale.clock.H*(g[3:]-g[:3]))
            for tau in (1/3, pi/2, pi/4):
                expected = f*sin(tau)*sin(scale.KICK)*(
                    cos(tau) + (cos(tau/2)**2-sin(tau/2)**2*d)*gap)
                p, m = [scale.flight(self.lower, tau, n, k)[1]
                        for k in (scale.KICK, -scale.KICK)]
                np.testing.assert_allclose(p-m, expected, atol=1e-13)

    def test_fits_holdouts_and_changed_law(self):
        for stock, fit in self.bank["fits"].items():
            visibility = 1. if stock in ("upper", "translated") else .9885332663854286
            gain = .5 if stock == "half_gain" else 1.
            for k, target in (("gain", gain), ("visibility", visibility),
                              ("mass", 2/(gain*visibility))):
                self.assertLess(fit[k][0], target)
                self.assertGreater(fit[k][1], target)
            for i in (2, 5):
                row = self.bank["panels"][stock][i]
                lo, hi = row["contrast"]
                a, b = row["parked_prediction"]
                self.assertLess(max(lo, a), min(hi, b))
        self.assertGreater(self.bank["ratio"][0], 1.01154)
        self.assertLess(self.bank["ratio"][1], 1.01167)
        hold = self.bank["panels"]["lower"][4]
        self.assertGreater(hold["contrast"][0], hold["parked_prediction"][1]+.0066)
        for stock in ("translated", "upper"):
            a, b = self.bank["panels"][stock][4]["contrast"]
            self.assertLess(a, 0)
            self.assertGreater(b, 0)

    def test_invalid_banks(self):
        long, short = [np.array(row["counts"]) for row in self.bank["panels"]["lower"][:2]]
        broken = long.copy()
        broken[1, 0, 1] -= 1
        for counts in (broken, long[:, :2], long.astype(float), long[::-1]):
            with self.assertRaises(ValueError):
                scale.weigh(counts, short)
        with self.assertRaises(ValueError):
            scale.weigh(short, long)


if __name__ == "__main__":
    unittest.main()
