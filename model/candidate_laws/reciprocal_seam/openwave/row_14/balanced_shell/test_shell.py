"""Independent incidence readout and failures for wrongly matched returns."""

import json
import unittest
import networkx as nx
import numpy as np

from . import compare as a

c = a.c


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        g, m = c.input_sphere()
        cls.lap, cls.j, cls.d = a.geometry(g, m)
        cls.n, cls.p = a.prices(m, cls.d, 2)
        cls.s = [i for i, r in enumerate(cls.d) if r == 2]
        cls.x = [i for i, r in enumerate(cls.d) if r > 2]
        B = nx.incidence_matrix(g, nodelist=range(80), oriented=True).toarray()
        cls.inside = np.flatnonzero(np.all(B[cls.x, :] == 0, axis=0))
        cls.D = np.linalg.pinv(B)
        cls.support = np.eye(80)[list(c.PATH)]
        cls.w = np.array([float(v) for v in c.weight(2).values()])
        cls.P = c.records(1)[:, :10] @ cls.support / 3
        cls.N = c.records(0)[:, :10] @ cls.support / 3

    def cost(self, q):
        return np.sum((q @ self.D.T) ** 2, axis=-1) / 2

    def test_direct(self):
        self.assertAlmostEqual(float(self.n), self.w @ self.cost(self.N), 12)
        for k in self.s + self.x:
            self.assertAlmostEqual(
                float(self.p[k]), self.w @ self.cost(self.P - np.eye(80)[k]), 12
            )
        for r, expected in [(2, 0.160470558), (3, 0.056280026), (4, -0.002536862)]:
            s = [i for i, t in enumerate(self.d) if t == r]
            x = [i for i, t in enumerate(self.d) if t > r]
            lam, raw, eq = a.solve(self.j, self.p, s, x)
            u = np.eye(80)[s].T @ np.array(lam, float).ravel()
            self.assertAlmostEqual(self.w @ self.cost(self.P - u), float(eq), 12)
            self.assertLess(abs(float(self.n - eq) - expected), 1e-9)
            self.assertGreater(raw, self.n)
            # Fluctuations of sharp words survive the mean-field condition.
            V = (self.P - u) @ self.D.T @ self.D[:, s + x]
            self.assertLess(np.ptp(self.w @ V), 1e-11)
            self.assertGreater(np.ptp(V[0]), 0.01)

    def test_every_word(self):
        h, prices = a.sweep(self.lap, self.j, self.p, self.s, self.x)
        self.assertEqual(sum(1 for v in prices.values() if v < self.n), 19)
        self.assertLess(prices[67], self.n)
        self.assertGreater(prices[12], self.n)
        for k, i in enumerate(self.x):
            e = np.eye(80)[i]
            u = np.eye(80)[self.s].T @ np.array(h[:, k], float).ravel()
            removal = self.D @ (u - e)
            self.assertLess(np.max(abs(removal[self.inside])), 1e-11)
            gap = self.cost(self.P - e) - self.cost(self.P - u)
            np.testing.assert_allclose(gap, self.cost(u - e), rtol=0, atol=1e-11)
        # Misidentifying which shell weights belong to a receiver is detectable.
        e = np.eye(80)[12]
        u = np.eye(80)[self.s].T @ np.array(h[:, self.x.index(67)], float).ravel()
        self.assertGreater(np.max(abs((self.D @ (u - e))[self.inside])), 0.01)
        self.assertGreater(np.ptp(self.cost(self.P - e) - self.cost(self.P - u)), 0.01)

    def test_broken_calibration(self):
        fake = self.p.copy()
        fake[67] += a.sp.Rational(1, 10**6)
        with self.assertRaises(AssertionError):
            a.solve(self.j, fake, self.s, self.x)

    def test_record(self):
        self.assertEqual(
            json.dumps(a.run(), indent=2) + "\n", (a.HERE / "result.json").read_text()
        )
