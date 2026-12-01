import itertools
import math
import unittest

import numpy as np
from scipy.optimize import linprog

from model.candidate_laws.reciprocal_seam.coupled.spin_test.polytope import (
    CHSH_SIGNS, TIE_TOLERANCE, game_signs, local_visibility, log_e_value,
    select_witness, stratified_log_e_value,
)


def local_vertices():
    signs = list(itertools.product((-1, 1), repeat=3))
    # A simultaneous flip at both ends leaves every product unchanged.
    return np.array([np.outer(a, b) for a in signs if a[0] == 1 for b in signs])


def local_by_mixture(correlation):
    vertices = local_vertices().reshape(-1, 9)
    equalities = np.vstack((np.ones(len(vertices)), vertices.T))
    return linprog(np.zeros(len(vertices)), A_eq=equalities,
                   b_eq=np.r_[1, correlation.flatten()], method="highs").success


class CartesianLocalityTests(unittest.TestCase):
    def test_exact_facet_geometry(self):
        vertices = local_vertices()
        self.assertEqual(len(vertices), 32)
        shapes = CHSH_SIGNS.reshape(len(CHSH_SIGNS), -1)
        self.assertEqual(len(np.unique(shapes, axis=0)), 72)
        np.testing.assert_array_equal(np.count_nonzero(shapes, axis=1), 4)
        for witness in CHSH_SIGNS:
            np.testing.assert_array_equal(sorted(np.count_nonzero(witness, axis=0)), [0, 2, 2])
            np.testing.assert_array_equal(sorted(np.count_nonzero(witness, axis=1)), [0, 2, 2])
            self.assertEqual(witness[witness != 0].prod(), -1)
            scores = (vertices * witness).sum(axis=(1, 2))
            self.assertEqual(set(scores), {-2, 2})
            saturated = vertices[scores == 2].reshape(-1, 9)
            self.assertEqual(np.linalg.matrix_rank(saturated - saturated[0]), 8)

    def test_separation_and_positivity_against_vertex_linear_program(self):
        source = np.random.default_rng(576)
        vertices = local_vertices()
        # Half of these are guaranteed local; the remainder challenge the facets.
        mixtures = np.einsum("nk,kij->nij", source.dirichlet(np.ones(32), 12), vertices)
        for table in itertools.chain(mixtures, source.uniform(-1, 1, (24, 3, 3))):
            _, score = select_witness(table)
            self.assertEqual(score <= 2 + TIE_TOLERANCE, local_by_mixture(table))
        invalid = np.zeros((3, 3))
        invalid[0, 0] = 1.2  # Each rectangle sum is below two.
        self.assertFalse(local_by_mixture(invalid))
        with self.assertRaises(ValueError):
            select_witness(invalid)

    def test_alignments_and_stratification(self):
        for axes in itertools.permutations(range(3)):
            for signs in itertools.product((-1, 1), repeat=3):
                matrix = np.eye(3)[list(axes)] * signs
                self.assertEqual(select_witness(matrix)[1], 2)
        d = 2 ** -0.5
        rotated = np.array([[d, -d, 0], [d, d, 0], [0, 0, 1]])
        tables = np.array([rotated, -rotated])
        indices, scores = select_witness(tables)
        np.testing.assert_allclose(scores, [math.sqrt(8)] * 2)
        self.assertNotEqual(indices[0], indices[1])
        self.assertEqual(select_witness(tables.mean(axis=0))[1], 0)
        np.testing.assert_allclose(local_visibility(tables), d)
        self.assertEqual(local_visibility(tables.mean(axis=0)), 1)
        self.assertTrue(local_by_mixture(d * rotated))
        self.assertFalse(local_by_mixture((d + 0.001) * rotated))
        # A rotation keeping the diagonal (1,1,1) fixed can violate a facet.
        axis = np.ones(3) / math.sqrt(3)
        skew = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]],
                         [-axis[1], axis[0], 0]])
        rotated = np.eye(3) + math.sin(0.2) * skew + (1 - math.cos(0.2)) * skew @ skew
        np.testing.assert_allclose(rotated @ axis, axis)
        self.assertGreater(select_witness(rotated)[1], 2)
        self.assertFalse(local_by_mixture(rotated))

    def test_tie_order_and_signed_win_convention(self):
        table = np.zeros((3, 3))
        table[2, 2] = TIE_TOLERANCE / 2
        index, score = select_witness(table)
        self.assertEqual(index, 0)
        self.assertEqual(score, 0)
        row, col = np.indices((3, 3))
        for index, witness in enumerate(CHSH_SIGNS):
            np.testing.assert_array_equal(game_signs(index, row, col), witness)
            self.assertEqual(select_witness(witness)[0], index)
            self.assertEqual(select_witness(witness)[1], 4)
        with self.assertRaises(ValueError):
            game_signs(0, -1, 1)
        with self.assertRaises(ValueError):
            game_signs(72, 0, 2)
        with self.assertRaises(ValueError):
            select_witness(np.full((3, 3), np.nan))

    def test_e_value_under_each_deterministic_local_strategy(self):
        # Four in-menu settings with at most three wins, five other settings.
        # One-step average factor at fixed strategy is <= 1 over all nine settings.
        vertices = local_vertices()
        for witness in CHSH_SIGNS:
            wins = np.count_nonzero(vertices * witness == 1, axis=(1, 2))
            expected = (5 + wins * 0.8 / 0.75 + (4 - wins) * 0.2 / 0.25) / 9
            self.assertLessEqual(expected.max(), 1 + 1e-14)
            self.assertEqual(set(wins), {1, 3})
        self.assertEqual(log_e_value(0, 0), 0)
        self.assertEqual(log_e_value(0, 1, 1), -math.inf)
        self.assertAlmostEqual(log_e_value(3, 0, 1), 3 * math.log(4/3))
        self.assertAlmostEqual(log_e_value(3, 2), 3*math.log(0.8/0.75) + 2*math.log(0.2/0.25))
        self.assertEqual(stratified_log_e_value([2, 3], [4, 5], [2, 0]), 0)
        self.assertAlmostEqual(stratified_log_e_value([2, 3], [4, 5], [2.4, 2.8]),
                               log_e_value(2, 4, 0.8) + log_e_value(3, 5, 0.85))
        for wins, losses in ((0, -1), (False, 1), ([0, 1], 2), (1.1, 1)):
            with self.assertRaises(ValueError):
                log_e_value(wins, losses)
        with self.assertRaises(ValueError):
            stratified_log_e_value(1, 0, np.iinfo(np.int64).min)
