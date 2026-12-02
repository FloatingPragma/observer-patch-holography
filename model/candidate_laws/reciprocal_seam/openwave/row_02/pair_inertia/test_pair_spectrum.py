"""Reconstruct the projected calculation from complete seam SWAPs and relative solutions."""

import math
import unittest

import numpy as np
from scipy.optimize import brentq

from model.candidate_laws.reciprocal_seam.openwave.row_02.pair_inertia import spectrum as s


def raw_swaps(n):
    basis = s.pair_basis(n)
    index = {x: i for i, x in enumerate(basis)}
    permutations = []
    for a in range(n):
        b = (a+1) % n
        swap = {a: b, b: a}
        permutations.append([index[tuple(sorted(swap.get(site, site) for site in pair))] for pair in basis])
    return np.array(permutations)


class PairSpectrum(unittest.TestCase):
    def test_all_modes_against_full_swap_and_translation(self):
        for n in s.LENGTHS:
            basis = s.pair_basis(n)
            index = {b: i for i, b in enumerate(basis)}
            swap = raw_swaps(n)
            shift = [index[tuple(sorted(((a+1) % n, (b+1) % n)))] for a, b in basis]
            for m in range(n):
                energy, psi = s.lowest_pair_state(n, m)
                k = 2*np.pi*m/n
                self.assertAlmostEqual(np.linalg.norm(psi), 1)
                self.assertGreater(psi[index[0, 1]].real, 0)
                self.assertAlmostEqual(psi[index[0, 1]].imag, 0)
                np.testing.assert_allclose(psi[shift], np.exp(1j*k)*psi, atol=1e-12)
                np.testing.assert_allclose((psi-psi[swap]).sum(axis=0)/2, energy*psi, atol=1e-12)
                # Enumerate two independent single-stock partitions at fixed total phase.
                floor = min(2-np.cos(2*np.pi*j/n)-np.cos(k-2*np.pi*j/n) for j in range(n))
                row = s.mode_record(n, m)
                self.assertAlmostEqual(row["independent_pair_floor"], floor)
                self.assertAlmostEqual(sum(row["separation_probabilities"]), 1)
                self.assertAlmostEqual(sum(row["one_seam_current_minus_zero_plus"]), 1)
                # Direct two-site current quadratures on just the forward seam (0,1).
                a = psi[[index[(0,p)] for p in range(2,n)]]
                b = psi[[index[(1,p)] for p in range(2,n)]]
                positive, negative = np.linalg.norm(a-1j*b)**2/2, np.linalg.norm(a+1j*b)**2/2
                self.assertAlmostEqual(row["center_velocity"], n*(positive-negative)/4)
                self.assertAlmostEqual(row["one_seam_antisymmetric"], np.linalg.norm(a-b)**2/2)
            self.assertEqual(sum(s.relative_matrix(n, m).shape[0] for m in range(n)), len(basis))

    def test_bound_shape_and_extended_low_modes(self):
        for n in s.LENGTHS:
            for m in range(1, n//2):
                q = math.cos(math.pi*m/n)
                parity = (-1)**m
                row = s.mode_record(n, m)
                if not row["below_relative_band"]:
                    self.assertGreaterEqual(row["energy"], row["relative_band_edge"] - 1e-12)
                    continue
                # Solve the boundary equation independently of the Hermitian matrix.
                def residual(z):
                    if z == 1:
                        return (1 if parity == 1 else 1-2/n) - q
                    return (z + parity*z**(n-1))/(1 + parity*z**n) - q
                z = brentq(residual, 0, 1, xtol=2e-15)
                self.assertAlmostEqual(row["energy"], 2-q*(z+1/z), places=11)
                d = np.arange(1, n//2+1)
                mass = (z**(d-1) + parity*z**(n-d-1))**2
                mass[-1] /= 2   # half as many distinct antipodal pairs
                np.testing.assert_allclose(mass/mass.sum(), row["separation_probabilities"], atol=1e-12)
            zero = s.mode_record(n, 0)
            self.assertAlmostEqual(zero["adjacent_probability"], 2/(n-1))
            self.assertAlmostEqual(zero["energy"], 0)
            self.assertAlmostEqual(s.mode_record(n, 1)["independent_pair_gap"], 0)
            third = s.mode_record(n, 3)
            self.assertEqual(third["below_relative_band"], n == 18)
            self.assertGreater(third["independent_pair_gap"], 0)

    def test_pi_controls_and_receipt(self):
        for n in s.LENGTHS:
            half = n//2
            energy, psi = s.lowest_pair_state(n, half)
            self.assertEqual(energy, 1)
            row = s.mode_record(n, half)
            self.assertAlmostEqual(row["adjacent_probability"], 1)
            self.assertAlmostEqual(row["independent_pair_gap"], 1)
            self.assertEqual(row["next_same_mode_gap"], 1)
            self.assertAlmostEqual(s.center_velocity(n, psi), 0)
            # Add one unit only to adjacent tag configurations, cancelling the
            # missing diagonal seam price. The same compact pi state survives
            # while its positive separation energy disappears.
            adjacent = np.array([b-a in (1, n-1) for a,b in s.pair_basis(n)])
            changed = (psi-psi[raw_swaps(n)]).sum(axis=0)/2 + adjacent*psi
            np.testing.assert_allclose(changed, row["independent_pair_floor"]*psi, atol=1e-12)
            np.testing.assert_allclose(s.lowest_pair_state(n, -1)[1], s.lowest_pair_state(n, 1)[1].conj(),
                                       atol=1e-12)
        self.assertTrue(s.matches(s.HERE / "spectrum.json", s.survey()))
