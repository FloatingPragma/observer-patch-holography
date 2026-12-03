from fractions import Fraction
import unittest

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_22.relaxed_potential import (
    FlowMinimum, MICRO, SCALE, exact_minimum, historical_transfer, survey,
)
from model.candidate_laws.reciprocal_seam.openwave.row_22.source_chart import load_chart


class FlowCertificate(unittest.TestCase):
    def assert_certified(self, flow, terminal, expected):
        low, high = flow.bracket(terminal)
        self.assertLessEqual(low, expected * SCALE**2)
        self.assertGreaterEqual(high, expected * SCALE**2)
        self.assertLess((high - low) * MICRO, SCALE**2)

    def test_one_seam_parallel_arms_and_boundary_short(self):
        edges = [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)]
        open_chart = FlowMinimum(0, edges)
        self.assert_certified(open_chart, 4, Fraction(2))
        self.assert_certified(open_chart, 1, Fraction(3, 4))
        self.assertEqual(exact_minimum(edges, 0, 1), Fraction(3, 4))
        # Two parallel links to the shorted ring, followed by two links back.
        wired = FlowMinimum(0, edges, (1, 2))
        self.assert_certified(wired, 1, Fraction(1, 2))
        self.assert_certified(wired, 3, Fraction(1))
        self.assert_certified(FlowMinimum(0, [(0, 1)], (0, 1)), 1, Fraction(0))

    def test_poor_float_solution_cannot_supply_a_certificate(self):
        flow = FlowMinimum(0, [(0, 1), (0, 2), (1, 2)])
        flow.solve = lambda rhs: rhs * 0
        with self.assertRaisesRegex(ValueError, "Unresolved terminal"):
            flow.bracket(1)

    def test_exact_native_steps_keep_the_finite_flux_word_in_the_thirds_ring(self):
        face = tuple(range(6))
        edges = [(i, (i + 1) % 6) for i in face]
        self.assertEqual(exact_minimum(edges, 0, 1), Fraction(5, 6))
        field = ElectricField(edges, {(0, 1): 1}, faces=[face])
        for inverse in (False, False, True, False, False):
            field.step(inverse=inverse)
            norm = sum(field.read(a, b)**2 for a, b in edges)
            denominator = norm.denominator
            while denominator % 3 == 0:
                denominator //= 3
            self.assertEqual(denominator, 1)
            self.assertGreater(norm, Fraction(5, 6))

    def test_independent_rational_bounds_on_archived_same_distance_and_reversal(self):
        chart = load_chart(12)
        boundary = {p for p, r in chart.rings.items() if r == 12}
        open_chart = FlowMinimum(chart.donor, chart.edges)
        wired = FlowMinimum(chart.donor, chart.edges, boundary)
        witnesses = (48006123, 48006722, 48006911)
        self.assertEqual([chart.journal_distance[p] for p in witnesses], [8, 8, 9])
        self.assertTrue(chart.exterior_certified.issuperset(witnesses))
        limits = []
        for p in witnesses:
            low = exact_minimum(chart.edges, chart.donor, p, boundary)
            high = exact_minimum(chart.edges, chart.donor, p)
            self.assert_certified(wired, p, low)
            self.assert_certified(open_chart, p, high)
            limits.append((low, high))
        self.assertGreater(limits[0][0] - limits[1][1], Fraction(1166913, MICRO))
        self.assertGreater(limits[0][0] - limits[2][1], Fraction(997716, MICRO))

    def test_ten_face_source_uses_refused_field_seams(self):
        chart = load_chart(24)
        data = historical_transfer(chart, survey(chart, chart.radius))
        first = data["cases"][0]
        self.assertEqual(first["ten_face_minimum"], "37/54")
        self.assertEqual(first["same_edges_with_refusals_removed"], "1749/2461")
        self.assertEqual(sum(r[2] != "0" for r in data["refused_seam_readings_in_opening_minimum"]), 5)
        dispositions = [r["ten_face_relative_to_bounds"] for r in data["cases"]]
        self.assertEqual((dispositions.count("below"), dispositions.count("above")), (10, 2))
