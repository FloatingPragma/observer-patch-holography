from itertools import product
import json
import unittest

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_22.booking_infima import HERE, integer_minimum
from model.candidate_laws.reciprocal_seam.openwave.row_22.source_chart import load_chart


class BookedInfima(unittest.TestCase):
    def test_integer_period_search_handles_skew_and_large_change_of_reference_path(self):
        k = sp.Matrix([[4, 3], [3, 4]])
        centre = sp.Matrix([sp.Rational(31, 3), -sp.Rational(26, 3)])
        b = -k*centre
        a = (centre.T*k*centre)[0]/2 + sp.Rational(1, 100)
        expected = min((a + b.dot(n) + (n.T*k*n)[0]/2, tuple(n))
                       for n in (sp.Matrix(v) for v in product(range(7, 14), range(-12, -5))))
        value, winner, relaxed, _ = integer_minimum(a, b, k)
        self.assertLess(expected[0], sp.Rational(1, 2))
        self.assertEqual(value, expected[0])
        self.assertEqual(relaxed, sp.Rational(1, 100))
        chosen = sp.Matrix(winner)
        self.assertEqual(a + b.dot(chosen) + (chosen.T*k*chosen)[0]/2, expected[0])

    def test_a_face_step_preserves_the_measured_winning_sector(self):
        # All 28 actual one-edge inputs lie in a minimizing integer sector.
        # Compute their stationary response together with dense floating linear
        # algebra from the directed contours, independent of the integer solver.
        chart = load_chart(24)
        receipt = json.loads((HERE / "booking-infima.json").read_bytes())
        cases = receipt["bookings"]
        rows = {e: i for i, e in enumerate(chart.edges)}
        c = np.zeros((len(rows), len(chart.faces)))
        for i, face in enumerate(chart.faces):
            for a, b in zip(face, face[1:] + face[:1], strict=True):
                c[rows[min(a, b), max(a, b)], i] = 1 if a < b else -1
        e = np.zeros((len(rows), len(cases)))
        for i, case in enumerate(cases):
            a, b = case["donor"], case["home"]
            e[rows[min(a, b), max(a, b)], i] = -1 if a < b else 1
        opening = e.copy()
        magnetic = np.zeros((len(chart.faces), len(cases)))
        for _ in range(3):
            magnetic -= (c.T @ e)/3
            e += (c @ magnetic)/3
        stationary = e - c @ np.linalg.solve(c.T @ c, c.T @ e)
        np.testing.assert_allclose(np.sum(stationary**2, axis=0)/2,
                                   [float(sp.Rational(case["infimum"])) for case in cases],
                                   rtol=0, atol=1e-12)
        self.assertEqual(sum(case["attained_on_opening"] for case in cases), 8)
        self.assertEqual(sum(case["strictly_above_full_gauss"] for case in cases), 27)
        self.assertEqual(sum(case.get("integer_windings") == [0, 0] for case in cases), 8)

        # Replay the stated pulse words and reverse their polarity on a second
        # copy. Keep all eight controls at their original openings throughout.
        programs = [case["finite_witness"] for case in cases]
        driven = sum(row["pulse"] is not None for row in programs)
        self.assertEqual(driven, 20)
        for polarity in (1, -1):
            e, magnetic = opening.copy(), np.zeros_like(magnetic)
            for tick in range(max(row["waits"] for row in programs)+1):
                if tick:
                    magnetic -= (c.T @ e)/3
                    e += (c @ magnetic)/3
                for i, row in enumerate(programs):
                    pulse = row["pulse"]
                    if pulse and pulse["first_pulse_tick"] <= tick <= row["waits"]:
                        face = chart.faces.index(tuple(pulse["face"]))
                        count = pulse["circulations"][tick-pulse["first_pulse_tick"]]
                        e[:, i] += polarity*count*c[:, face]
            energy = ((e**2).sum(axis=0) + (magnetic**2).sum(axis=0)
                      - (magnetic*(c.T @ e)).sum(axis=0)/3)/2
            if polarity == 1:
                np.testing.assert_allclose(energy, [float(sp.Rational(row["field_contrast_budget"]))
                                                    for row in programs], rtol=0, atol=1e-12)
            else:
                self.assertEqual(sum(energy > .5+1e-12), driven)
