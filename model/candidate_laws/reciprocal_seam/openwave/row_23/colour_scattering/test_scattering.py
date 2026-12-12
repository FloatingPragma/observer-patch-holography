"""Independent displacement recurrence and controls for the two-colour reader."""

import json
import unittest

import sympy as sp
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_23.colour_scattering import (
    measure as m,
    orders,
    parity,
    shared,
)


class Scattering(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((m.HERE / "readings.json").read_text())

    def test_direct_equations(self):
        for row in self.data["scales"]:
            mu = m.R(row["mu"])
            vector = list(map(m.R, row["terminal_from_one"]))
            self.assertEqual(sum(vector), 1)
            for j, x in enumerate(vector):
                avg = (vector[0] + vector[-1]) / 2
                before = vector[j - 1] if j else avg
                after = vector[j + 1] if j < 8 else avg
                self.assertEqual((mu + 2) * x - before - after, mu if j == 0 else 0)
            self.assertEqual(vector[2] + vector[-3], m.R(row["at_three"]))
            self.assertEqual((vector[0] + vector[-1]) / mu, m.R(row["response"]))

    def test_changed_joint_rule(self):
        ref, other = (
            sp.Matrix(self.data[k]).applyfunc(m.R) for k in ("independent", "two_bonds")
        )
        B, G = m.terminal(ref, 1), m.terminal(other, 1)
        self.assertNotEqual(G, m.forecast(B, m.vertex(G, B)[2]))
        with self.assertRaises(ValueError):
            m.band_test(G, B)

    def test_signed_difference(self):
        law = orders.bounds(self.data)
        a, b = m.R(law["A"]), m.R(law["B"])
        x = sp.Symbol("x")
        shifted = a * (1 - x) ** 2 + b * x**2 - 2 * m.R(law["gap_floor"])
        self.assertEqual(
            sp.expand(shifted - (a + b) * (x - m.R(law["minimizing_hold"])) ** 2), 0
        )

    def test_parity(self):
        report = json.loads((m.HERE / "parity.json").read_text())
        self.assertEqual(report, parity.result())
        for row in report["infinite_selector"]:
            probabilities = [m.R(z) for pair in row["bins"] for z in pair]
            self.assertEqual(sum(probabilities) + m.R(row["failure"]), 1)

    def test_mimic_and_coherent(self):
        words = [(a, b) for a in range(10) for b in range(10) if a != b]

        def swap(a, k):
            return (k + 1) % 10 if a == k else k if a == (k + 1) % 10 else a

        adj = [
            [words.index((swap(a, k), swap(b, k))) for k in range(10)] for a, b in words
        ]
        observed = json.loads((m.HERE / "orders.json").read_text())
        self.assertEqual(observed["coherent"], orders.coherent(words, adj))
        incomplete = {
            "red": [[[0], 0, [0], [1], [1]]],
            "green": [[[1], 0, [1], [0], [0]]],
            "both": [[[0, 1], 0, [0, 1], [0, 1], [0, 1]]],
        }
        with self.assertRaisesRegex(ValueError, "copies disagree"):
            orders.permutations(incomplete)

    @pytest.mark.collider
    def test_shared_control(self):
        shared.verify(m.HERE.parents[6] / "large-defect-collider")

    def test_changed_command(self):
        import numpy as np

        single = np.eye(m.N, dtype=int)
        together = np.eye(m.N * (m.N - 1), dtype=int)
        changed = single.copy()
        changed[[0, 1]] = changed[[1, 0]]
        phase = single.copy()
        phase[0, 0] = -1
        for action in (changed, phase):
            with self.assertRaisesRegex(ValueError, "command mismatch"):
                shared.command(together, single, action)
