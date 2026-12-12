"""Checks on amplitude budgets, terminal quadratures and the displaced detector."""

import json
import subprocess
import unittest
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt

import numpy as np

from .arms import HERE, controls
from .score import LOOPS, RAW, residual


class Positive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.field, terms = controls()
        cls.words = terms[-2]
        cls.sources = terms[-4]
        cls.receipt = json.loads(RAW.read_bytes())
        cls.loops = np.array(json.loads(LOOPS.read_bytes()), dtype=np.int64)

    def test_complete_isometry(self):
        # Orthogonal dilation of one ancilla preparation per source.
        weights = dict(self.receipt["weights"])
        M = self.receipt["controller_M"]
        V = np.zeros((81 + 63, 81))
        for k, (i, j) in enumerate(self.sources.items()):
            V[81 + k, j] = weights[i] / sqrt(M)
        for j in range(81):
            p = M - sum(weights[i] ** 2 for i, u in self.sources.items() if u == j)
            self.assertGreaterEqual(p, 0)
            V[j, j] = sqrt(p / M)
        self.assertLess(abs(V.T @ V - np.eye(81)).max(), 1e-14)
        success = np.linalg.norm(V[81:] @ np.ones(81) / 9) ** 2
        self.assertAlmostEqual(
            success, float(F(self.receipt["given_herald"])), places=14
        )

    def test_angles(self):
        # Synthetic phases stress-test both signs of the actual reconstruction.
        weights = dict(self.receipt["weights"])
        den = sqrt(sum(x * x for x in weights.values()))
        gain = float(F(self.receipt["visibility_lower"]))
        total = 0
        for i, v in weights.items():
            for h, w in weights.items():
                if sum(x != y for x, y in zip(self.words[i], self.words[h])) != 2:
                    continue
                x = v / den * np.exp(1j * i**2)
                u = w / den * np.exp(1j * h**3)

                def read(z):
                    p = abs(x + z * gain * u) ** 2 / 4 + (1 - gain**2) * abs(u) ** 2 / 4
                    self.assertTrue(0 <= p <= 1)
                    return p

                total += abs(read(1) - read(-1) + 1j * (read(1j) - read(-1j)))
        self.assertAlmostEqual(total, float(F(self.receipt["score_lower"])), places=12)
        broken = self.loops.copy()
        broken[0, 10, 0] += 1
        with self.assertRaisesRegex(ValueError, "closing error"):
            residual(*self.field, broken)

    def test_collider(self):
        # Re-evolve one eligible pair on the Collider with its exact fractions.
        path = HERE.parents[9] / "large-defect-collider/docs/LSS/sphere-field.js"
        self.assertEqual(
            sha256(path.read_bytes()).hexdigest(),
            "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e",
        )
        E, B, C, k = self.field
        left = [np.argmax(r) for r in C]
        right = [np.argmin(r) for r in C]
        self.assertTrue(all(sum(x) == 0 for x in C))
        pairs = [
            (a, b)
            for a, x in enumerate(self.words.values())
            for b, y in enumerate(self.words.values())
            if sum(u != v for u, v in zip(x, y)) == 2
        ]
        a, b = max(pairs, key=lambda t: np.linalg.norm(E[t[0]] - E[t[1]]))
        packet = dict(
            left=list(map(int, left)),
            right=list(map(int, right)),
            corners=k.tolist(),
            E=(E[a] - E[b]).tolist(),
            B=(B[a] - B[b]).tolist(),
        )

        def check(table):
            packet["pulses"] = (table @ C[:, :26].T).tolist()
            return F(
                subprocess.check_output(
                    ["node", HERE / "detector.mjs", path],
                    input=json.dumps(packet).encode(),
                ).decode()
            )

        self.assertGreater(check(self.loops[a] - self.loops[b]), 1)
        self.assertLess(check(self.loops[b] - self.loops[a]), F(1, 10**6))
