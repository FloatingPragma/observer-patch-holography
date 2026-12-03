"""Controls for the finite signed-report reader and its source decoder."""

from fractions import Fraction
from itertools import product
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_29 import pulse_identification as study


class PulseIdentificationTest(unittest.TestCase):
    def test_packed_distance_matches_disagreements_in_actual_symbols(self):
        examples = list(product((-1, 0, 1), repeat=3))
        words = []
        for example in examples:
            word = (0, 0)
            for value in example:
                word = study.add_symbols(word, value, 3, Fraction(1, 3))
            seen = set()
            for bit in range(3):
                faulty = study.change_report(word, bit)
                self.assertEqual(study.distance(faulty, word), 1)
                self.assertEqual(faulty[0] & faulty[1], 0)
                seen.add(faulty)
            self.assertEqual(len(seen), 3)
            words.append(word)
        for a, first in zip(examples, words, strict=True):
            for b, second in zip(examples, words, strict=True):
                self.assertEqual(study.distance(first, second), sum(x != y for x, y in zip(a, b, strict=True)))
        self.assertEqual(study.decode((0, 0), [(1, 0), (0, 1)]), (1, [0, 1]))

    def test_transfer_matches_face_and_seam_updates_on_a_two_face_chart(self):
        boundary = np.array([[1, 0], [1, -1], [1, 0], [0, 1], [0, 1]], dtype=object)
        gram = np.array(boundary.T @ boundary, dtype=np.int64)
        electric = 3 * boundary
        magnetic = np.zeros((2, 2), dtype=object)
        for predicted, scale in study.forecast(gram, [1, 0], 24):
            magnetic = magnetic - Fraction(1, 3) * boundary.T @ electric
            electric = electric + Fraction(1, 3) * boundary @ magnetic
            np.testing.assert_array_equal(predicted, scale * magnetic[[1, 0]])

    def test_tight_ternary_radius_and_tie(self):
        first = (0b1010, 0b0100)
        second = (0b0101, 0b1010)
        library = [first, second]
        label = study.separation(library, ["a", "b"], 0)
        self.assertEqual(label["global_minimum_distance"], 4)
        self.assertEqual(label["guaranteed_correctable_reports"], 1)
        nearby, indices = study.copy_disagreements(first, second, 1, 4)
        self.assertEqual(indices, [0])
        self.assertEqual(study.decode(nearby, library), (1, [0]))
        midpoint, indices = study.copy_disagreements(first, second, 2, 4)
        self.assertEqual(indices, [0, 1])
        self.assertEqual(midpoint[0] & midpoint[1], 0)
        self.assertEqual(study.decode(midpoint, library), (2, [0, 1]))
        alias = study.separation([(0, 0), (0, 0)], ["parked", "below floor"], 0)
        self.assertEqual(alias["global_minimum_distance"], 0)
        self.assertIsNone(alias["guaranteed_correctable_reports"])
