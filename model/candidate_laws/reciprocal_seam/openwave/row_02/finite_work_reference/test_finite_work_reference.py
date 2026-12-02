"""Independent controls for the finite work reservoir on a released strict pair."""

import json
from fractions import Fraction
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02 import herald
from model.candidate_laws.reciprocal_seam.openwave.row_02.finite_work_reference import measure as m
from model.experiments.joined_seam.current_epoch import oriented_cell_frames


class FiniteWorkReference(unittest.TestCase):
    def test_native_word_and_receipt(self):
        direction = oriented_cell_frames()[1][:, 1]
        self.assertEqual(direction[2], 0)
        axis = np.asarray(direction, dtype=float).ravel()
        axis /= np.linalg.norm(axis)
        turn, _, _, _ = m.apparatus()
        np.testing.assert_allclose(turn, -np.einsum("i,ijk->jk", axis, m.PAULI), atol=1e-12)
        self.assertTrue(m.matches(m.HERE / "receipt.json", m.summary()))

    def test_verifier_rejects_receipt_scalar_type_changes(self):
        expected = m.summary()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            for key, changed in (("positive_port", True), ("pulse_count", 6.0)):
                altered = dict(expected, **{key: changed})
                (path / "receipt.json").write_text(json.dumps(altered), encoding="utf-8")
                with patch.object(m, "HERE", path), patch.object(m, "summary", return_value=expected), \
                        patch.object(sys, "argv", ["measure", "--verify"]):
                    with self.assertRaisesRegex(ValueError, "Receipt differs"):
                        m.main()

    def test_nonintegral_gap_is_decided_before_rung_arithmetic(self):
        for gap in (1.0, Fraction(2)):
            np.testing.assert_array_equal(m.sine_weight(gap), m.sine_weight(int(gap)))
        for gap in (Fraction("1e-400"), Fraction("1.000000000000000000001"), 1e-20, -1e-20):
            np.testing.assert_array_equal(m.sine_weight(gap), np.eye(m.LEVELS)[m.INITIAL_WEIGHT])
            np.testing.assert_array_equal(m.resonant_gate(gap), np.eye(2 * m.LEVELS))
            self.assertEqual(m.ceiling(gap), 0)
            self.assertAlmostEqual(m.panel(gap)["coherent"][1], 0)

    def test_upstream_herald_rejects_ambiguous_receipts(self):
        expected = herald.run()
        original = json.dumps(expected)
        changed = json.loads(original)
        changed["arms"]["formed"]["outside_in_any_record"] = False
        variants = [(json.dumps(changed), "Herald receipt differs"),
                    ('{"law":"other",' + original[1:], "duplicate JSON key")]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            for contents, error in variants:
                (path / "herald.json").write_text(contents, encoding="utf-8")
                with patch.object(herald, "HERE", path), patch.object(herald, "run", return_value=expected), \
                        patch.object(sys, "argv", ["herald", "--verify"]):
                    with self.assertRaisesRegex(ValueError, error):
                        herald.main()

    def test_all_resonant_sectors_and_spectral_bound(self):
        n = m.LEVELS
        rungs = np.arange(n)
        for gap in [*range(-n, n + 1), -0.5, 0.5]:
            gate = m.resonant_gate(gap)
            energies = np.r_[rungs, rungs + gap]
            np.testing.assert_allclose(energies[:, None]*gate, gate*energies, atol=1e-12)
            np.testing.assert_allclose(gate.conj().T @ gate, np.eye(2*n), atol=1e-12)
            if gap and float(gap).is_integer():
                charge = -np.sign(gap) * (rungs // abs(gap))
                total_charge = np.r_[charge, charge - 1]
                np.testing.assert_allclose(total_charge[:, None]*gate, gate*total_charge, atol=1e-12)
            if gap:
                adjacency = (abs(rungs[:, None] - rungs) == abs(gap)).astype(float)
                self.assertAlmostEqual(np.linalg.norm(adjacency, 2)**2 / 4, m.ceiling(gap))
            results = m.panel(gap)
            self.assertAlmostEqual(results["coherent"][1], m.ceiling(gap))
            for rung in rungs:
                zz = results[f"sharp_{rung}"][0][2, 2]
                expected = np.zeros_like(zz)
                # The two original signs each occur with mass 1/2. Keep the
                # original sign and rung when the opposite sign is inaccessible.
                for original in [0, 2]:
                    displacement = gap if original == 0 else -gap
                    destination = rung + displacement
                    partner = 2-original
                    if float(destination).is_integer() and 0 <= destination < n:
                        expected[partner, partner, int(destination)] += .5
                    else:
                        expected[original, partner, rung] += .5
                np.testing.assert_allclose(zz, expected, atol=1e-12)

    def test_same_sharp_readings_with_wrong_turn_phase(self):
        # A local Z after the stroke leaves the full weight/Z law alone.
        n = m.LEVELS
        ket = m.sine_weight(1)
        density = np.outer(ket, ket)
        gate = m.resonant_gate(1)
        true, fidelity = m.read(gate, density)
        wrong, changed = m.read(np.kron(m.PAULI[2], np.eye(n)) @ gate, density)
        np.testing.assert_allclose(true[2, 2], wrong[2, 2], atol=1e-12)
        self.assertGreater(fidelity - changed, .8)
        self.assertGreater(np.max(abs(true[:2, :2] - wrong[:2, :2])), .02)
        # A separately powered turn preserves the reference exactly and gives
        # the same initial/final rung law for every hypothetical stock gap.
        powered = np.kron(m.apparatus()[0], np.eye(n))
        unpaid, perfect = m.read(powered, density)
        self.assertAlmostEqual(perfect, 1)
        np.testing.assert_allclose(unpaid[0, 1].sum(axis=(0, 1)), np.diag(density), atol=1e-12)
        energies = np.r_[np.arange(n), np.arange(n) + 1]
        self.assertGreater(np.linalg.norm(energies[:, None]*powered - powered*energies), 1)

    def test_arbitrary_conserving_unitaries_and_mixed_weights(self):
        rng = np.random.default_rng(1282)
        n = m.LEVELS
        for gap in [1, -2, 4, 8, 0.5, 12]:
            energies = np.r_[np.arange(n), np.arange(n) + gap]
            gate = np.zeros((2*n, 2*n), complex)
            for energy in np.unique(energies):
                block = np.where(energies == energy)[0]
                gaussian = rng.normal(size=(len(block), len(block))) + 1j*rng.normal(
                    size=(len(block), len(block)))
                gate[np.ix_(block, block)] = np.linalg.qr(gaussian)[0]
            factor = rng.normal(size=(n, 3)) + 1j*rng.normal(size=(n, 3))
            mixed = factor @ factor.conj().T
            mixed /= np.trace(mixed)
            probabilities, fidelity = m.read(gate, mixed)
            self.assertLessEqual(fidelity, m.ceiling(gap) + 1e-12)
            np.testing.assert_allclose(probabilities[:, :, 1], 0, atol=1e-12)
            np.testing.assert_allclose(probabilities[:, :, :, 1], 0, atol=1e-12)
