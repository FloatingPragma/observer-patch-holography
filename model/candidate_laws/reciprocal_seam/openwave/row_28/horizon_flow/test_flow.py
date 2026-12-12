"""Check the geometry, the independent Gaussian formula and falsification."""

from fractions import Fraction as F
import json
import unittest

import numpy as np

from . import measure as m


class TestFlow(unittest.TestCase):
    def test_receipt(self):
        self.assertEqual(m.run(), json.loads((m.HERE / "receipt.json").read_bytes()))

    def test_overlap_control(self):
        # Replace the two groups by one common oscillator. Its modular
        # energy is constant. A false separation must be rejected.
        matrix = (np.array([[m.D]], dtype=object), F(0))
        with self.assertRaises(AssertionError):
            m.certify([matrix, matrix], [matrix, matrix], 0)
        self.assertTrue(m.positive(np.array([[2, 1], [1, 2]], dtype=object)))
        with self.assertRaises(AssertionError):
            m.positive(np.array([[1, 2], [2, 1]], dtype=object))

    def test_spectral_oracle(self):
        # Factor the two covariance blocks without using the inverse
        # resolvent formula. Retain the central shift of total flux.
        _, blocks = m.data()
        n = 16
        X, P = [np.array(a[:n, :n], float) / m.cal.GRID for a in blocks]
        j = np.eye(n)[1:]
        j[:, 0] = -1
        L = np.linalg.cholesky(X[1:, 1:])
        mean = P.sum(axis=1)
        R = np.eye(n) - np.outer(mean, np.ones(n)) / mean.sum()
        V = R @ P @ R.T
        lam, U = np.linalg.eigh(L.T @ V[1:, 1:] @ L)
        nu = np.sqrt(lam)
        gaps = np.log((nu + 0.5) / (nu - 0.5))
        x = (np.linalg.solve(L.T, U)).T @ j
        p = (L @ U).T @ R[1:]
        G = x.T @ np.diag(nu * gaps) @ x
        H = p.T @ np.diag(gaps / nu) @ p + np.ones((n, n)) / mean.sum()
        for (matrix, _), target in zip(m.matrices(*blocks, n), [G, H], strict=True):
            np.testing.assert_allclose(
                np.array(matrix, float) / m.D, target, atol=1e-7, rtol=0
            )

    def test_diamond_inversion(self):
        # T_B = twice T_A, tanh(H T_A/4) = 1/3, radial scale R=5.
        u = F(1, 3)
        v = 2 * u / (1 + u * u)
        a, b = [10 * y / (1 + y * y) for y in (u, v)]
        c = (u / v + v / u) / 2
        A, B = F(1), F(2)
        t = F(101, 100)
        f, g = [c * B + (A - c * B) * cosh for cosh in [t, 2 * t * t - 1]]
        inferred = (A - g) / (2 * (A - f)) - 1
        self.assertEqual(inferred, t)
        weight = (t * A - f) / ((t - 1) * B)
        self.assertEqual(weight, c)
        k = (2 * c * a * b - a * a - b * b) / ((c * c - 1) * a * a * b * b)
        self.assertEqual(k, F(1, 25))
        self.assertEqual(2 * u / v - 1, u * u)


if __name__ == "__main__":
    unittest.main()
