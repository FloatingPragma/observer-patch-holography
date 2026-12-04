import cmath
from fractions import Fraction
from math import cos, pi, sin, sqrt
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_08 import incoming_collision as collision


def spectral_propagator(t):
    """Direct parity resolution on the two equivalent guide ends and the middle."""
    phase = cmath.exp(-1j * 51 * t / 4)
    s = sin(sqrt(297) * t / 4)
    c = cos(sqrt(297) * t / 4)
    even = phase * (c + 1j * 17 * s / sqrt(297))
    middle = phase * (c - 1j * 17 * s / sqrt(297))
    cross = phase * 2j * s / sqrt(297)
    odd = cmath.exp(-1j * 17 * t / 2)
    return np.array([[(even + odd) / 2, cross, (even - odd) / 2],
                     [cross, middle, cross],
                     [(even - odd) / 2, cross, (even + odd) / 2]])


class IncomingCollision(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chart, _, cls.words, cls.twice_h = collision.apparatus()
        cls.result = collision.report()

    def test_exact_parity_spectrum_for_several_times_and_all_sources(self):
        for t in (0, 0.125, collision.FAST_PERIOD / 2, pi, collision.FAR_GATE / 2, collision.FAR_GATE):
            analytic = spectral_propagator(t)
            for i in range(3):
                np.testing.assert_allclose(abs(analytic[:, i])**2, collision.flight(self.twice_h, i, t),
                                           atol=1e-12, rtol=0)

    def test_position_records_and_unconditional_outgoing_energy(self):
        a, b = collision.LEAD[:2]
        oriented_edge = tuple(sorted((a, b)))
        # At the midpoint of the 74-period appointment the middle amplitude is
        # zero. Reading the native first lead pointer distinguishes the two ends.
        half = spectral_propagator(collision.FAR_GATE / 2)
        input_at_half = half[:, 2]
        self.assertLess(abs(input_at_half[1]), 1e-13)
        classes = {}
        for i, word in enumerate(self.words):
            classes.setdefault(word.pointer[oriented_edge], []).append(i)
        self.assertEqual(sorted(classes.values()), [[0], [1, 2]])
        read_arrival = sum(abs(sum(half[0, i] * input_at_half[i] for i in group))**2 for group in classes.values())
        coherent_arrival = abs((half @ input_at_half)[0])**2
        self.assertAlmostEqual(2 * read_arrival, coherent_arrival, places=13)

        per_outcome = self.result["far_calorimeter_by_position_and_outcome"]
        rows = {r["preparation"]: r for r in self.result["trials"]}
        for trial, expected_hit in (("outer_launch", coherent_arrival),
                                    ("midpoint_which_end_record", read_arrival),
                                    ("middle_launch", Fraction(4, 297))):
            event = rows[trial]
            self.assertAlmostEqual(event["joint_probabilities"]["cleared"], float(expected_hit / 2), places=8)
            self.assertAlmostEqual(event["expected_free_wave_energy_per_preparation"],
                                   float(expected_hit * Fraction(35, 816)), places=8)
            self.assertAlmostEqual(event["zero_lead_energy_probability_after_tag_read"],
                                   float(expected_hit * Fraction(2, 3)), places=8)
            self.assertAlmostEqual(sum(event["joint_probabilities"].values()), 1, places=8)
        self.assertEqual(per_outcome[0]["cleared"]["far_wave_energy"], "35/408")
        for response in per_outcome[1:]:
            self.assertEqual(response["no_contact"]["probability"], "1")
            self.assertEqual(response["no_contact"]["far_wave_energy"], "0")

    def test_relative_tree_field_energy_in_each_position(self):
        outer_edges = set(self.words[0].pointer) - set(self.chart.edges)
        self.assertEqual(len(outer_edges), 2)
        for i, word in enumerate(self.words):
            self.assertEqual(sum(Fraction(word.pointer[e])**2 for e in outer_edges) / 18, Fraction(i, 2))
            for pair in self.chart.edges:
                self.assertEqual(word.pointer[pair], self.words[0].pointer[pair])
