"""Independent controls for frequency partners, branch transport, and step-size calibration."""

from fractions import Fraction
import unittest

import numpy as np
from sympy import I, Matrix, Rational, sqrt

from model.candidate_laws.reciprocal_seam.openwave.row_29 import aperture_spectrum as spectral
from model.candidate_laws.reciprocal_seam.openwave.row_29 import material_readout as material
from model.candidate_laws.reciprocal_seam.openwave.row_29 import polarization_channels as study


class PolarizationChannelsTest(unittest.TestCase):
    def test_constituent_rank_with_odd_loops_and_anchor(self):
        for parts in ([(0, 1), (1, 2)], [(0, 1), (1, 2), (2, 0)], [(0, 1), (1, 2), (2,)],
                      [(0,), (0, 1), (2, 3), (3, 4), (5,)]):
            rows = max(max(pair) for pair in parts) + 1
            actual = Matrix(rows, len(parts), lambda i, j: int(i in parts[j])).rank()
            self.assertEqual(spectral.rank_ceiling(parts), actual)

    def test_cyclic_probe_ignores_static_sector_and_repeated_roots(self):
        gram = np.diag([0, 0, 4, 7, 7]).astype(np.int64)
        self.assertEqual(spectral.cyclic_rank(gram, 5), 2)
        self.assertEqual(spectral.cyclic_rank(np.diag([4, 7, 11]), 3), 3)

    def test_held_radial_record_and_unexcited_controls(self):
        series = list(study.radial_series([1, 0, 0], 7))
        self.assertEqual(study.infer_radial_operator(series), Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]]))
        series[-1][1] += 1
        with self.assertRaisesRegex(ValueError, "held snapshot"):
            study.infer_radial_operator(series)
        with self.assertRaisesRegex(ValueError, "misses a spatial direction"):
            study.infer_radial_operator(list(study.radial_series([1, 0, -1], 7)))

    def test_reference_interferometer_observes_phase_and_field_which_path_records(self):
        baseline = ((1,), 0, None, (2,), 1/sqrt(2))
        for phase, prob in ((1, 1), (-1, 0), (I, Rational(1, 2))):
            partner = ((2,), 1, None, (2,), phase/sqrt(2))
            rho = material.reduced_matter([baseline, partner])
            self.assertEqual(material.color_reference_probability(rho, 0), prob)
        partner = ((2,), 1, None, (3,), 1/sqrt(2))
        self.assertEqual(material.color_reference_probability(material.reduced_matter([baseline, partner]), 0),
                         Rational(1, 2))

    def test_booked_waveforms_and_released_apertures(self):
        data = study.result()
        guide = data["booked_three_arm_opening"]
        rows = guide["first_independent_pulse_readings"]
        self.assertEqual([r["wait"] for r in rows], [1, 1, 2, 3, 4, 5, 6])
        target = Matrix([[2, -1], [-1, 2]]) / 9**5
        self.assertEqual(Matrix(rows[-1]["launch_by_receiver_contrast"]), target)
        self.assertEqual(Fraction(rows[-1]["determinant"]), target.det())
        self.assertEqual(guide["standing_mode_cosine_per_step"], "2/3")
        self.assertEqual(guide["common_launch_hub_at_first_update"], "3")
        shifted = guide["field_shift_through_booked_material"]
        self.assertEqual(shifted["symbolic_branch_counts_over_49_stock_pairs"], {"ordinary": 55, "booked": 49})
        self.assertEqual(shifted["histories_per_preparation"], 8)
        self.assertEqual(shifted["distinct_final_field_words_off_and_on"], [2, 2])
        self.assertEqual(shifted["final_shift_nonzero_words"], 79)
        self.assertEqual((shifted["color_reference_plus_probability"], shifted["after_unread_reference_copy"]),
                         ("1", "1/2"))
        phases = guide["radial_phase_on_native_screen_translations"]
        period, spokes = phases["phase_denominator_per_turn"], phases["primitive_spokes"]
        self.assertEqual(tuple(map(sum, zip(*spokes, strict=True))), (0, 0))
        for m, residues in enumerate(phases["possible_phase_sums_modulo_one_turn_by_mode"], 1):
            self.assertNotIn(0, residues)
            # Two primitive spokes form a basis, so a matching covector's phases must be on this grid.
            self.assertFalse(any(all((u*p + v*q) % period in (m, period - m) for u, v in spokes)
                                 for p in range(period) for q in range(period)))
        cases = data["complete_apertures"]
        a, b = cases["six_seams"], cases["six_and_ten_seams"]
        self.assertEqual((a["opened_faces"], b["opened_faces"]), (188, 501))
        self.assertEqual(a["positive_gram_eigenvalue_count_by_multiplicity"], {"1": 165, "2": 2, "6": 1, "13": 1})
        self.assertEqual(b["positive_gram_eigenvalue_count_by_multiplicity"], {"1": 225})
        self.assertEqual((a["components"][0]["faces"], a["components"][0]["distinct_positive_lower"]), (103, 103))
        repeats = [c["repeated_factors"] for c in a["components"] if c["repeated_factors"]]
        self.assertEqual(repeats, [[{"coefficients": [1, -7], "multiplicity": 2}]] * 3)
        self.assertEqual([(c["faces"], c["positive_rank_upper"], c["distinct_positive_lower"])
                          for c in b["components"]], [(490, 218, 218), (7, 4, 4), (3, 2, 2), (1, 1, 1)])
        for case, bound in ((a, 36), (b, 64)):
            self.assertLess(case["step_control"]["maximum_absolute_row_sum_K3"], bound**3)
        h = b["step_control"]
        self.assertGreater(Fraction(h["rayleigh_numerator"], h["rayleigh_denominator"]), 36)
