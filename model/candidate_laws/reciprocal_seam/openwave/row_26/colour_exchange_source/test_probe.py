"""Independent position representation and exact response checks."""

from fractions import Fraction
import json
from math import factorial
import unittest

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.colour_exchange_source import probe


def chart(stations, bonds):
    pairs = [(green, blue) for green in stations for blue in stations if green != blue]
    matrix = np.zeros((len(pairs), len(pairs)), dtype=np.int64)
    for a, b in bonds:
        permute = {a: b, b: a}
        for i, (green, blue) in enumerate(pairs):
            ending = permute.get(green, green), permute.get(blue, blue)
            matrix[i, i] += 1
            matrix[pairs.index(ending), i] -= 1
    return pairs, matrix


class TestColourProbe(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((probe.HERE / "probe.json").read_bytes())
        cls.ring = range(10)
        cls.bonds = [(j, (j+1) % 10) for j in cls.ring]
        cls.pairs, cls.matrix = chart(cls.ring, cls.bonds)
        cls.blue = np.array([b for g, b in cls.pairs])
        cls.radius = np.array([min(b, abs(b-1), 10-b) for b in cls.blue])

    def test_native_signed_columns_and_source_energy(self):
        native = probe.twice_generator(probe.native_bonds())
        np.testing.assert_array_equal(native, self.matrix)
        for k in (2, 3, 4, 5):
            rows = self.receipt["launch_by_ring_index"][str(k)]["source"]
            ids = [self.pairs.index((g, k)) for g in (0, 1)]
            for label, sign in (("plus", 1), ("minus", -1)):
                v = np.array([1, sign])
                expected = int(v @ self.matrix[np.ix_(ids, ids)] @ v)
                self.assertEqual(expected, rows[label]["ring_energy_quarters"])
            delta = np.subtract(rows["minus"]["bond_odd_quarters"],
                                rows["plus"]["bond_odd_quarters"])
            np.testing.assert_array_equal(delta, [4]+[0]*9)

    def test_spectral_propagation_all_joint_endpoints_and_reflections(self):
        energies, modes = np.linalg.eigh(self.matrix/2)
        reflection = [self.pairs.index(((1-g) % 10, (1-b) % 10))
                      for g, b in self.pairs]
        for k, row in self.receipt["launch_by_ring_index"].items():
            for t, record in row["dwell"].items():
                phases = np.exp(-1j*int(t)*energies)
                for label, sign in (("plus", 1), ("minus", -1)):
                    def distribution(start):
                        initial = (modes[self.pairs.index((0, start))]
                                   + sign*modes[self.pairs.index((1, start))])/np.sqrt(2)
                        return np.abs(modes @ (phases*initial))**2

                    joint = distribution(int(k))
                    blue = [sum(joint[self.blue == j]) for j in self.ring]
                    expected = record[label]
                    np.testing.assert_allclose(joint*10**12, expected["joint"], atol=.51, rtol=0)
                    np.testing.assert_allclose(np.array(blue)*10**12, expected["blue"], atol=.51, rtol=0)
                    np.testing.assert_allclose(joint, distribution((1-int(k)) % 10)[reflection],
                                               atol=2e-14, rtol=0)

    def test_exact_onsets_against_nested_detector_commutators(self):
        # i^n [K,[...,[K,D]...]]/(2^n n!) gives the Heisenberg series.
        # ||ad_K|| <= 16 and n <= 10; these int64 matrices cannot overflow.
        masks = {**{f"blue_at_{j}": self.blue == j for j in self.ring},
                 "mean_blue_hops_to_opening_bond": self.radius,
                 "blue_on_opening_bond": self.radius == 0}
        live = np.array([min((g-b) % 10, (b-g) % 10) for g, b in self.pairs])
        masks.update(mean_blue_green_hops=live, blue_next_to_green=live == 1)
        for name, mask in masks.items():
            operator = np.diag(mask.astype(np.int64))
            found = {}
            for order in range(11):
                for k in (2, 3, 4, 5):
                    i, j = (self.pairs.index((g, k)) for g in (0, 1))
                    z = int(operator[i, j]+operator[j, i])
                    if z and k not in found:
                        self.assertEqual(order % 2, 0)
                        first = Fraction(-z*(-1)**(order//2), 2**order*factorial(order))
                        found[k] = [order, str(first)]
                operator = self.matrix @ operator - operator @ self.matrix
            for k in (2, 3, 4, 5):
                row = self.receipt["launch_by_ring_index"][str(k)]
                self.assertEqual(found[k], row["odd_minus_even_first_nonzero_degree_and_coefficient"][name])

    def test_boundary_shutter_versus_separate_eight_site_guide(self):
        guide = np.zeros((8, 8))
        for j in range(7):
            edge = np.eye(8)[j] - np.eye(8)[j+1]
            guide += np.outer(edge, edge)/2
        after = np.abs(expm(-4j*guide)[:, 5-2])**2
        expected = self.receipt["shutter_control_launch_5_dwell_4_blue"]
        np.testing.assert_allclose(np.r_[0, 0, after]*10**12, expected, atol=.51, rtol=0)
        self.assertLess(after[3], 0.16)

    def test_poisson_law_blue_random_walk_and_complete_joint_law(self):
        row = self.receipt["poisson_full_exchange_control"]
        k, t = row["launch"], row["dwell"]
        mixture = np.array([int(b == k and g in (0, 1))/2 for g, b in self.pairs])
        expected = expm((-t/2)*self.matrix) @ mixture
        np.testing.assert_allclose(10**12*expected, row["joint_both_preparations"], atol=.51, rtol=0)
        hand = np.eye(10)
        diffusion = (np.roll(hand, 1, 0)+np.roll(hand, -1, 0))/2-hand
        blue = expm(t*diffusion)[:, k]
        np.testing.assert_allclose(blue*10**12, row["blue_both_preparations"], atol=.51, rtol=0)

    def test_certified_rounding_bound(self):
        self.assertEqual(self.receipt["taylor_degree"], 120)
        self.assertLess(Fraction(32**121, factorial(121)), Fraction("1.65e-19"))


if __name__ == "__main__":
    unittest.main()
