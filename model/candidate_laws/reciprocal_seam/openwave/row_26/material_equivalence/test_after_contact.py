"""Independent propagation, calibration and source-custody controls."""

from fractions import Fraction as Q
from unittest import TestCase

from scipy.special import jv

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence import after_contact as run


class PostContactTests(TestCase):
    def test_receipt(self):
        self.assertTrue(matches(run.RECEIPT, run.experiment()))

    def test_winding_resolved_homogeneous_propagator(self):
        # A lifted nearest-neighbour hop of magnitude 1/2 has probabilities J_n(t)^2.
        t = Q(3, 8)
        expected = [sum(jv(n, float(t))**2 for n in range(-48, 49) if (4+n)%6 == j)
                    for j in range(6)]
        for tag in run.TAGS:
            actual, _, _, _ = run.taylor(tag, -1, 4, Q(8), t, native=True)
            for measured, reference in zip(actual, expected, strict=True):
                self.assertAlmostEqual(float(measured), reference, places=14)

    def test_charge_memory_and_reversible_preparation(self):
        self.assertEqual(run.contact_preparations()["0:2pi"], "0")
        for tag in run.TAGS:
            for edge in range(6):
                self.assertEqual(run.pointer(7, edge, tag)-run.pointer(1, edge, tag), 3)

    def test_contact_formula_for_a_different_gain(self):
        for tag in run.TAGS:
            for vacancy in (0, 1, 2):
                a = run.taylor(tag, vacancy, 4, Q(2, 3), Q(3, 8), native=True, phase=-1)
                b = run.taylor(tag, vacancy, 4, Q(2, 3), Q(3, 8), native=False, phase=-1)
                self.assertEqual(a, b)
