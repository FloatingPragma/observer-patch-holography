"""Recompute line intensities and independently test finite-number blocks."""

from pathlib import Path
import json
import unittest
import numpy as np
from . import certify as check
from ...quantum_flight.launch import complete


class CoverageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = json.loads(check.listen.SOURCE.read_bytes())
        cls.raw = cls.source["prediction"]
        cls.data = json.loads(Path(__file__).with_name("bounds.json").read_bytes())
        cls.table = cls.data["weights_floor"]

    def test_receipt(self):
        self.assertEqual(check.derive(), self.data)

    def test_intensities(self):
        f, _ = complete()
        self.assertEqual(f.edges[82], (52, 56))
        x = f.field[82] ** 2
        w = np.array(self.table) / check.UNIT
        np.testing.assert_allclose(w, x / x.sum(), rtol=0, atol=1.03e-12)
        d = np.array(self.raw) @ [1, 1j] / self.source["unit"]
        values = np.linalg.eigvalsh((d.conj() * w) @ d.T)
        np.testing.assert_allclose(
            values, [0.064301913907, 0.08568644657], rtol=0, atol=2e-12
        )

    def test_counterfeits(self):
        with self.assertRaisesRegex(ValueError, "aperture"):
            check.validate(self.table[::-1], self.raw)
        with self.assertRaisesRegex(ValueError, "intensity"):
            check.validate(self.table[:-1], self.raw)
        duplicate = [self.raw[0]] * 2
        with self.assertRaisesRegex(ValueError, "contraction"):
            check.validate(self.table, duplicate)
        with self.assertRaisesRegex(ValueError, "principal"):
            check.minors.matrix_check(duplicate)

    def test_multiple_quanta(self):
        # Form matrices directly, independently of the scalar inequalities.
        for g in [0.08568, 0.08569]:
            for f in [0.06430, 0.06431]:
                for n in [1, 2, 3, 5, 13, 40]:
                    k = np.arange(n + 1)
                    r = np.hstack(
                        [
                            np.diag(np.sqrt(g * k))[1:, :],
                            np.diag(np.sqrt(f * (n - k)))[:-1, :],
                        ]
                    )
                    s = np.tile(g * k + f * (n - k), 2)
                    T = r.T @ r
                    m = np.linalg.eigvalsh((T / np.sqrt(s)) / np.sqrt(s[:, None]))[-1]
                    self.assertAlmostEqual(m, 1 + g / (g + (n - 1) * f))
                    self.assertLess(
                        np.linalg.eigvalsh(0.9072 * T - np.diag(s))[-1], 0.0604
                    )
                    cap = np.linalg.eigvalsh(0.9072 * T - 1.4261184 * np.diag(s))[-1]
                    self.assertLess(cap, 0.02866 if n == 1 else 0)
