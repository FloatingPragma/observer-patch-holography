"""Check signed plate readings for a finite exchange dimer with a live oscillator."""

import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm


def dimer():
    a = np.diag(np.sqrt(np.arange(1, 8)), 1)
    shift = expm(.35 * (a.T - a))
    site = 2 * a.T @ a + .5 * np.eye(len(a))
    h = np.block([[site, -shift.T / 2], [-shift / 2, site]])
    x = np.kron(np.diag([0, 1]), np.eye(len(a)))
    return h, x


def split(state, effect, plate, q):
    plus = expm(1j*q*plate) @ state
    minus = expm(-1j*q*plate) @ state
    return float((np.vdot(plus, effect @ plus) - np.vdot(minus, effect @ minus)).real)


class PlateTest(unittest.TestCase):
    def test_equal_record_phases_allow_a_contrast(self):
        # A bin can look conserved at integer records and fail between them.
        h = np.diag([0., 2*np.pi])
        x = np.ones((2, 2)) / 2
        bin_effect = np.array([[1., -1j], [1j, 1.]]) / 2
        step = expm(-1j*h)
        np.testing.assert_allclose(step.conj().T @ bin_effect @ step, bin_effect)
        contrast = split(np.array([1., 0.]), bin_effect, x, np.pi/2)
        self.assertAlmostEqual(contrast, 1.)
        self.assertAlmostEqual(contrast, np.linalg.norm(h @ x - x @ h, 2) / np.pi)

    def test_base_contrast_exceeds_the_alias_bound(self):
        bench = json.loads(Path(__file__).with_name("weigh.json").read_text(encoding="utf-8"))
        base = bench["base"]
        epsilon = base["filter"]["conditional_excited_weight_bound"]
        current = base["recoil"]["current_norm_bound"]
        alias_bound = 2*np.sqrt(epsilon) + bench["step"] * current / np.pi
        self.assertLess(alias_bound, .15940)
        self.assertGreater(base["recoil"]["signed_current_half_difference"][0]/current, .52845)

    def test_conserved_bins_and_filter_residue(self):
        h, x = dimer()
        _, lines = np.linalg.eigh(h)
        g = lines[:, 0]
        p = g @ x @ g
        self.assertAlmostEqual(p, .5)
        epsilon = .007
        orthogonal = (x @ g - p*g) / np.sqrt(p*(1-p))
        accepted = np.sqrt(1-epsilon)*g + 1j*np.sqrt(epsilon)*orthogonal
        for q in (.14, -1.35, np.pi/2):
            allowance = 2 * abs(np.sin(q)) * np.sqrt(epsilon*(1-epsilon))
            differences = []
            for vector in lines.T:
                bin_effect = np.outer(vector, vector)
                self.assertAlmostEqual(split(g, bin_effect, x, q), 0.)
                differences.append(split(accepted, bin_effect, x, q))
            self.assertAlmostEqual(abs(differences[0]), allowance)
            self.assertAlmostEqual(sum(map(abs, differences))/2, allowance)

    def test_gap_bound_for_a_changing_detector(self):
        h, x = dimer()
        energy, lines = np.linalg.eigh(h)
        gap = energy[1] - energy[0]
        self.assertGreater(gap, .9)
        g = lines[:, 0]
        vector = np.sqrt(.99)*g + .1j*lines[:, 1]
        effect = np.outer(vector, vector.conj())
        defect = np.linalg.norm((h @ effect - effect @ h) @ g)
        p = g @ x @ g
        for q in (.21, -.76, np.pi/2):
            actual = split(g, effect, x, q)
            self.assertAlmostEqual(actual, -4*np.sin(q)*(g @ effect @ x @ g).imag)
            bound = 4*abs(np.sin(q))*np.sqrt(p*(1-p))*defect/gap
            self.assertGreater(abs(actual), .97*bound)
            self.assertLessEqual(abs(actual), bound)
