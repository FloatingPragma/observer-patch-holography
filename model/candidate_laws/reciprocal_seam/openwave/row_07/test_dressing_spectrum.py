"""Independent checks for the passive exchange port and its finite-support ceiling."""

from dataclasses import replace
from fractions import Fraction
import math
import unittest

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_04.local_visibility import aperture
from model.candidate_laws.reciprocal_seam.openwave.row_07.dressing_spectrum import (
    common_preparation, detector_ports, finite_controls, replay_packet, sine_control, translate,
    unsigned_product_overlap,
)
from model.candidate_laws.reciprocal_seam.openwave.row_07.exchange_routes import native_cases, prepare, route_words


class DressingSpectrumTests(unittest.TestCase):
    def test_unsigned_product_uses_the_same_field_phase_on_every_route(self):
        length = 31
        axis = (-1.)**np.arange(length) * np.sin(np.arange(1, length + 1) * np.pi / (length + 1))
        packet = np.einsum("a,b,c,d->abcd", axis, axis, axis, axis)
        total = np.sum(packet**2)
        for shifts in ((0, 0, 0, 0), (1, 0, 0, 0), (-1, 0, 0, 0),
                       (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, -1, 0, 0)):
            before = tuple(slice(max(0, -s), length - max(0, s)) for s in shifts)
            after = tuple(slice(max(0, s), length - max(0, -s)) for s in shifts)
            overlap = np.sum(packet[before] * packet[after]) / total
            self.assertAlmostEqual(unsigned_product_overlap(axis, shifts), overlap, places=12)

    def test_fragmented_support_uses_longest_run(self):
        # A hole splits the compression into three blocks; phase or direction
        # of the path analyzer cannot change the spectral endpoint.
        support = (0, 1, 2, 5, 6, 8)
        shift = np.zeros((len(support), len(support)), dtype=complex)
        for i, k in enumerate(support):
            if k + 1 in support:
                shift[support.index(k + 1), i] = np.exp(1j * (k + 0.3) ** 2)
        for angle in (0, 0.27, math.pi / 2, math.pi):
            rotated = np.exp(1j * angle) * shift
            largest = np.linalg.eigvalsh((rotated + rotated.conjugate().T) / 2)[-1]
            self.assertAlmostEqual(largest, math.cos(math.pi / 4))

    def test_optimal_minus_port_for_nonconstant_link_phases(self):
        for n in (1, 2, 4, 17, 127):
            obs = sine_control(n)
            self.assertAlmostEqual(obs["x_minus"], math.cos(math.pi / (2 * (n + 1))) ** 2, places=11)
            self.assertLess(obs["x_minus"], 1)
            self.assertEqual(obs["y_plus"], 0.5)

    def test_counting_identical_packets_with_distinct_two_port_outputs(self):
        obs = finite_controls(5)
        self.assertEqual(obs["flat"]["x_minus"], "1/10")
        self.assertEqual(obs["alternating"]["x_minus"], "9/10")
        self.assertEqual(obs["quarter_turn"]["y_plus"], "9/10")
        self.assertEqual(obs["coincident_minus"]["x_minus"], "1")
        self.assertEqual(obs["coincident_i"]["y_plus"], "1")
        for row in obs.values():
            for axis in ("x", "y"):
                self.assertEqual(Fraction(row[axis + "_minus"]) + Fraction(row[axis + "_plus"]), 1)

    def test_orthogonal_spectator_records_destroy_an_apparent_field_overlap(self):
        # Each component carries a distinguishable spectator through both arms.
        reference = {(0, "a"): 1, (1, "b"): sp.I}
        exchange = {(1, "a"): 1, (2, "b"): sp.I}
        self.assertEqual(set(detector_ports(reference, exchange).values()), {sp.Rational(1, 2)})
        with self.assertRaises(ValueError):
            translate({0: 1}, {0: 2}, 1)

    def test_forward_replay_rejects_reversing_the_pulled_back_displacement(self):
        chart = aperture()
        stocks, field = prepare(chart)
        case = next(c for c in native_cases() if c.name == "ring_cw" and c.schedule == "interleaved")
        words = route_words()
        self.assertEqual(replay_packet(case, chart, stocks, field, words),
                         {"x_plus": "1/3", "x_minus": "2/3", "y_plus": "2/3", "y_minus": "1/3"})
        wrong = replace(case, input_displacement=tuple(-d for d in case.input_displacement))
        with self.assertRaisesRegex(ValueError, "match full terminal readouts"):
            replay_packet(wrong, chart, stocks, field, words)

    def test_common_checkerboard_cannot_reverse_an_even_translation(self):
        chart = aperture()
        stocks, field = prepare(chart)
        cases = tuple(replace(c, input_displacement=tuple(2 * x for x in c.input_displacement))
                      if (c.name, c.schedule) == ("ring_ccw", "stopped") else c for c in native_cases())
        with self.assertRaisesRegex(ValueError, "one signed lattice basis vector"):
            common_preparation(cases, chart, stocks, field, route_words())


if __name__ == "__main__":
    unittest.main()
