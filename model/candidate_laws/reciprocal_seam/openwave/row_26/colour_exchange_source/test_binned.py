"""Check the energy-bin predictor against the unreduced blue detector."""

import json
from itertools import permutations
import unittest

import numpy as np
from scipy.linalg import eigh, expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source import binned


class TestEnergyBins(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = json.loads((binned.probe.HERE / "binned.json").read_bytes())
        cls.words = list(permutations(range(10), 2))
        cls.twice = np.zeros((90, 90), dtype=int)
        for i, word in enumerate(cls.words):
            for a in range(10):
                b = (a+1) % 10
                swap = {a: b, b: a}
                other = tuple(swap.get(x, x) for x in word)
                cls.twice[i, i] += 1
                cls.twice[cls.words.index(other), i] -= 1
        cls.target = binned.target_grid(cls.twice)
        cls.weights = np.array(cls.record["range_weight_numerators"], dtype=np.int64)

    def test_compressed_release_and_bin_detector(self):
        energies, modes = eigh(self.twice/2)
        bins = np.searchsorted(np.arange(1, 10)*0.4+0.01, energies)
        ids = [self.words.index((g, 0)) for g in range(3, 8)]
        score = (modes[ids] * (self.weights[bins]/self.record["weights_denominator"])) @ modes[ids].T
        propagator = expm((-2j)*self.twice)[:, ids]
        distance = np.array([min(b, 10-b) for _, b in self.words])
        direct = propagator.conj().T @ (distance[:, None] * propagator)
        self.assertLess(np.linalg.norm(direct.real-score, 2), 1e-9)
        self.assertGreater(np.linalg.norm(direct.imag, 2), 0.01)
        self.assertGreater(np.min(abs(energies[:, None] - np.array(binned.EDGES, dtype=float))), 0.008)

    def test_degenerate_basis_and_solver_independence(self):
        for driver in ("evr", "evd"):
            energies, modes = eigh(self.twice/2, driver=driver)
            values = binned.bin_weights(energies, modes, self.target)
            np.testing.assert_array_equal(values, self.weights)
            bound, gap = binned.certify(self.twice, energies, modes, self.weights, self.target)
            self.assertLess(bound, binned.RANGE_ERROR)
            self.assertGreater(gap, binned.SEPARATION)

    def test_certificate_detects_wrong_bin_score_and_misassigned_mode(self):
        energies, modes = eigh(self.twice/2)
        wrong = self.weights.copy()
        wrong[0] += binned.WEIGHT_SCALE
        error, _ = binned.certify(self.twice, energies, modes, wrong, self.target)
        self.assertGreater(error, 0.01)
        # Exact projection using a conveniently relabelled approximate spectrum
        # would miss the error. The full Hamiltonian residual detects the swap.
        energies[[0, -1]] = energies[[-1, 0]]
        error, gap = binned.certify(self.twice, energies, modes, self.weights, self.target)
        self.assertGreater(error, 1)
        self.assertLess(gap, 0)

    def test_correct_eigenvalues_with_distorted_frame(self):
        energies, modes = eigh(self.twice/2)
        # A nonunit column scale leaves HQ-QD effectively zero. The Gram
        # estimate has to reject the resulting falsely normalized frame.
        modes[:, 0] *= 1.0001
        error, gap = binned.certify(self.twice, energies, modes, self.weights, self.target)
        self.assertGreater(error, 1e-4)
        self.assertGreater(gap, binned.SEPARATION)

    def test_full_certificate_replays(self):
        self.assertEqual(self.record, binned.result())


if __name__ == "__main__":
    unittest.main()
