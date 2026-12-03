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

    def test_partial_delays_keep_the_censoring_inequality_strict(self):
        # Two four-tick legs allow at most eight ticks for the unread side.
        self.assertEqual(study.completion_verdict((4, 4, 4, 4, 4, None), 8), "incompatible")
        # With six-tick legs a nine-tick final reading supplies an actual completion.
        incomplete = (6, 6, 6, 6, 6, None)
        self.assertEqual(study.completion_verdict(incomplete, 8), "undecided")
        self.assertEqual(study.completion_verdict((*incomplete[:5], 9), 9), "compatible")
        self.assertEqual(study.completion_verdict((None,) * 6, 8), "undecided")
        # A detected three-tick side exceeds the sum of its measured one-tick legs.
        self.assertEqual(study.completion_verdict((1, 1, None, 3, None, None), 8), "incompatible")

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
        self.assertEqual(result["euclidean_completion_counts"],
                         {floor: {"incompatible": 46} for floor in result["absolute_magnetic_floors"]})
        faint = [row["first_ticks_by_floor"][-1] for row in result["tripods"]]
        censored = [ranges for ranges in faint if None in ranges]
        self.assertEqual(len(censored), 28)
        self.assertEqual(sum(ranges.count(None) for ranges in censored), 41)
        for ranges in censored:
            self.assertEqual(ranges[:3], (1, 1, 1))
            for (a, b), distance in zip(study.PAIRS[3:], ranges[3:], strict=True):
                if distance is None:
                    self.assertLessEqual(ranges[a - 1] + ranges[b - 1], result["free_ticks"])
        self.assertEqual(result["tripods"][0]["first_ticks_by_floor"][2], (1, 1, 1, 5, 5, 5))
        native = result["native_bookings"]
        self.assertEqual((native["distinct_senders"], native["directed_histories"]), (78, 436))
        self.assertEqual(native["all_directed_histories_sha256"],
                         "6999cb26158daa29912cd1ee6943b7bbb04eb42762bb16b287aadc9bfe43d164")
        records = native["parked_subtracted_magnetic_words"]
        direct = {(row["sender"], row["receiver"]): row["free_ticks_1_to_8"] for row in records}
        self.assertEqual(len(direct), 24)
        for (i, j), values in direct.items():
            self.assertEqual(values, direct[j, i])
