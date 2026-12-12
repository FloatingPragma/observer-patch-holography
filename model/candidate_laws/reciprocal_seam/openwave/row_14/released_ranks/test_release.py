"""Literal inventory, cavity clock and endpoint controls independent of colour orbits."""

import json
from math import atan
import unittest

import numpy as np

from . import release as r


DATA = json.loads((r.HERE / "receipt.json").read_text())


def encode(words):
    return words @ (8 ** np.arange(words.shape[1]))


def pairs(left, right, allowed_a, allowed_b):
    # Test every proper unordered partition by swapping packed endpoint bits.
    x = encode(left)
    y = encode(right)
    support_left = set(encode(allowed_a).tolist())
    support_right = set(encode(allowed_b).tolist())
    keep = np.ones(len(x), bool)
    masks = np.arange(1, 2 ** (left.shape[1] - 1))
    selectors = (masks[:, None] >> np.arange(left.shape[1])) & 1
    for mask in encode(7 * selectors):
        change = (x ^ y) & mask
        keep &= np.fromiter(
            (
                a not in support_left or b not in support_right
                for a, b in zip((x ^ change).tolist(), (y ^ change).tolist())
            ),
            bool,
            len(x),
        )
    return keep


class Release(unittest.TestCase):
    def test_literal_splits(self):
        for p in range(2):
            table = r.column(p)
            w = np.array(list(table))
            groups = np.asarray(list(table.values()))
            gap = np.zeros((len(w), 1), int)
            a, b = np.hstack((gap, w)), np.hstack((w, gap))
            chosen = pairs(a, b, a, b)
            self.assertEqual(np.bincount(groups[chosen]).tolist(), [888, 1008, 888])
            v = w[:, r.PERM]
            both = np.array([tuple(x) in table for x in v])
            rank = pairs(w[both], v[both], w, w)
            self.assertEqual(np.bincount(groups[both][rank]).tolist(), [48] * 3)
            self.assertTrue(np.all(w[both][rank] != v[both][rank]))
            self.assertTrue(np.all(a[chosen] != b[chosen]))

    def test_prices_and_kicks(self):
        for p, records in enumerate(DATA["readings"]):
            for launch in records["launches"]:
                h = r.app.finite(p, launch["preparation_duty_x2"], -3 * p)
                folded = h[:15, :15] + h[:15, 15:][:, ::-1]
                u = np.linalg.eigh(folded)[1][:, 0]
                blocks = np.r_[u, u[::-1]].reshape(10, 3) / np.sqrt(2)
                for price in launch["prices"]:
                    _, raw = r.app.prices(p, 2 * price["return_thirds"])
                    per_hole = (raw[:, 1:].sum(axis=1) + raw.T + 36 * r.app.S * p) / (
                        4 * 18 * r.app.S
                    )
                    lo, hi = price["whole_x1e8"]
                    for sign in (0, 1, -1, 2, -2):
                        angle = sign * 2 * atan(1 / 20)
                        kicked = blocks * np.exp(-1j * angle * np.arange(10)[:, None])
                        observed = abs(kicked) ** 2
                        np.testing.assert_allclose(observed, blocks**2, atol=1e-14)
                        self.assertLess(lo, (observed * per_hole).sum() * 1e8)
                        self.assertGreater(hi, (observed * per_hole).sum() * 1e8)
                        vac = np.vdot(kicked[9], kicked[0])
                        np.testing.assert_allclose(
                            vac / abs(vac), np.exp(9j * angle), atol=1e-14
                        )
                        # Resolving h before recombination removes this term.
                        density = kicked @ kicked.conj().T
                        self.assertEqual(np.diag(np.diag(density))[0, 9], 0)

    def test_mode_and_damping(self):
        # Compute the free step as two real shears, and compare the sharp
        # detector correction with its rotating mode form.
        lam = np.linspace(1e-4, 9.0, 10001)
        w = np.sqrt(lam * (1 - lam / 36))
        theta = np.arccos(1 - lam / 18)
        np.testing.assert_allclose(np.sin(theta) / w, 1 / 3, atol=1e-11)
        e, b = np.ones_like(lam), np.zeros_like(lam)
        for n in (1, 2):
            b = b - np.sqrt(lam) * e / 3
            e = e + np.sqrt(lam) * b / 3
            q = (e - 1) ** 2 + b**2 - (e - 1) * b * np.sqrt(lam) / 3
            np.testing.assert_allclose(q, 2 * (1 - np.cos(n * theta)), atol=1e-13)
            for d in (15, 24, 34, 49):
                self.assertGreater(
                    min(np.exp(-d * q / (72 * w))), float(r.attenuation(d, n))
                )

    def test_price_reference(self):
        for p, records in enumerate(DATA["readings"]):
            for result in records["references"]:
                b = result["return_thirds"]
                self.assertEqual(result["slide_phase_x108"], (9 + 6 * b) * p)
                for i in range(3):
                    w = r.template((2, 1, 0), 0, i, p)
                    f = r.gate.fields(w, b)
                    _, g = r.gate.run(w, f, range(9))
                    # Gaussian quadrature of the c4 one-record phase.
                    v = np.arange(1, 12)
                    x, y = np.polynomial.hermite.hermgauss(60)
                    z = np.exp(
                        1j
                        * ((np.asarray(g) - f) @ v * x + np.dot(g, g) - np.dot(f, f))
                        / 108
                    )
                    self.assertAlmostEqual(
                        np.angle(y @ z) * 108, result["slide_phase_x108"], places=10
                    )
