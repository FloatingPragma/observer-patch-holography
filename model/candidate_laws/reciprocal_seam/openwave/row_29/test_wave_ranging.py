"""Falsifiers for reciprocal first-arrival ranging and its held geometry test."""

from fractions import Fraction
import unittest

from sympy import simplify, sqrt, sympify

from model.candidate_laws.reciprocal_seam.openwave.row_29 import wave_ranging as study


class WaveRangingTest(unittest.TestCase):
    def test_detector_includes_boundary_and_retains_missed(self):
        series = [Fraction(0), Fraction(-1, 9), Fraction(2, 9)]
        self.assertEqual(study.arrival(series, Fraction(0)), 2)
        self.assertEqual(study.arrival(series, Fraction(1, 9)), 2)
        self.assertEqual(study.arrival(series, Fraction(1, 8)), 3)
        self.assertIsNone(study.arrival(series, 1))
        self.assertIsNone(study.arrival([0, 0], 0))

    def test_euclidean_controls_and_withheld_baseline(self):
        # A regular tetrahedron and a line in which B and C coincide.
        self.assertEqual(study.gram_verdict([1, 1, 1, 1, 1, 1]), "compatible")
        training = (1, 1, 1, 2, 2)
        self.assertEqual(study.collinear_holdout(training), 0)
        self.assertEqual(study.gram_verdict((*training, 0)), "compatible")
        self.assertEqual(study.gram_verdict((*training, 2)), "incompatible")
        self.assertEqual(study.gram_verdict((*training, None)), "missed")
        self.assertEqual(study.collinear_holdout((1, 2, 3, 3, 2)), 25)
        with self.assertRaises(ValueError):
            study.collinear_holdout((1, 1, 1, 1, 1))

    def test_signed_remote_material_sender(self):
        camera, edges, faces, _ = study.load_chart()
        positive = study.charge_launches(camera, edges, faces, [45])
        negative = study.charge_launches(camera, edges, faces, [45], -1)
        self.assertEqual(positive[:2], negative[:2])
        self.assertGreater(len(positive[1][45]), 1)
        parked, forward, reverse = positive[2], positive[3][45], negative[3][45]
        for p, q in edges:
            self.assertEqual(forward.read(p, q) - parked.read(p, q), parked.read(p, q) - reverse.read(p, q))
        self.assertEqual(parked.divergence(), forward.divergence())
        self.assertEqual(parked.divergence(), reverse.divergence())
        for field in (parked, forward, reverse):
            field.step()
        for face in faces:
            self.assertEqual(forward._magnetic[face] - parked._magnetic[face],
                             parked._magnetic[face] - reverse._magnetic[face])

    def test_exact_common_error_and_its_attaining_control(self):
        pulses = (1, 1, 1, 2, 2, 2)
        expected = (2 - sqrt(3)) / (1 + sqrt(3))
        for scale in (1, 3):
            control = study.euclidean_resolution(tuple(scale * x for x in pulses))
            error = sympify(control["minimum_common_absolute_error"])
            spoke = sympify(control["attaining_center_to_leaf"])
            leaf = sympify(control["attaining_leaf_to_leaf"])
            self.assertEqual(simplify(error - scale * expected), 0)
            self.assertEqual(simplify(spoke - scale - error), 0)
            self.assertEqual(simplify(leaf - sqrt(3)*spoke), 0)

    def test_receivers_and_censored_tripods(self):
        result = study.experiment()
        self.assertEqual(result["component_faces"], 103)
        self.assertEqual(result["ideal_BC_holdout"], [{"predicted_squared": "0", "measured_squared": 4,
                                                      "tripods": 46}])
        self.assertEqual(result["euclidean_gram_counts"]["1"], {"incompatible": 18, "missed": 28})
        self.assertEqual(result["tripods"][0]["first_ticks_by_floor"][2], (1, 1, 1, 5, 5, 5))
        records = result["native_bookings"]["parked_subtracted_magnetic_words"]
        direct = {(row["sender"], row["receiver"]): row["free_ticks_1_to_8"] for row in records}
        self.assertEqual(len(direct), 24)
        for (i, j), values in direct.items():
            self.assertEqual(values, direct[j, i])
