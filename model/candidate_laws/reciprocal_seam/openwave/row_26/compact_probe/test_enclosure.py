"""Independent checks for the active enclosure observer and exact contact identity."""

from itertools import combinations
import json
import unittest

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import enclosure as e
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe.source import fixtures


class EnclosureTests(unittest.TestCase):
    def test_only_adjacent_port_gradients_correct_the_hard_core_product(self):
        edges = [(0, 1), (0, 3), (2, 1), (3, 2), (3, 1)]
        adj = e.neighbors(4, edges)
        for f, g in (({0: 1, 2: -1}, {0: 2, 1: -3}), ({1: 1}, {3: -2}),
                     ({1: 2, 2: 1}, dict.fromkeys(range(4), 1))):
            actual = e.two_step(adj, e.product(f, g))
            free1 = e.product(e.one_step(adj, f), g)
            free2 = e.product(f, e.one_step(adj, g))
            for a, b in combinations(range(4), 2):
                difference = actual.get((a,b), 0)-free1.get((a,b), 0)-free2.get((a,b), 0)
                expected = 0 if b not in adj[a] else 2*(f.get(a, 0)-f.get(b, 0))*(g.get(a, 0)-g.get(b, 0))
                self.assertEqual(difference, expected)

    def test_controlled_local_stock_swaps_read_the_complete_return(self):
        # A three-leaf star has the compact eigenmode (|1>-|2>)/sqrt(2)
        # at energy 1/2. Keep the driven leaf at 3 and the held reservoir at 4.
        n = 5
        h = np.zeros((2**n, 2**n))
        def swap(a, b):
            cols = np.arange(2**n)
            flips = ((cols >> a) ^ (cols >> b)) & 1
            return np.eye(2**n)[cols ^ ((flips << a) | (flips << b))]
        for leaf in (1, 2, 3):
            h += (np.eye(2**n)-swap(0, leaf))/2
        u = expm(-1j*2*h)
        state = np.zeros(2**n)
        state[[2**4+2, 2**4+4]] = np.array([1., -1.])/np.sqrt(2)
        pulse = swap(3, 4)
        off = u @ state
        on = pulse @ u @ pulse @ state
        self.assertAlmostEqual(np.linalg.norm(on), 1)
        # Full branch overlap traces all ports and the held reservoir.
        coherence = np.vdot(off, on)
        adj = e.neighbors(4, [(0, i) for i in (1, 2, 3)])
        pair = e.product({1: 1, 2: -1}, {3: 1})
        raw = e.moments(pair, lambda v: e.two_step(adj, v, offset=12), e.DEGREE)
        # The shifted polynomial measures exp(+i6t) times the two-tag return.
        rotated = coherence * np.exp(1j*(6-.5)*2)
        for component, (lo, hi) in zip((rotated.real, rotated.imag), e.probability_brackets(raw, 2), strict=True):
            self.assertLessEqual(lo/e.SCALE, (1+component)/2)
            self.assertGreaterEqual(hi/e.SCALE, (1+component)/2)

    def test_each_complete_registered_arm_resolves_only_the_interacting_body(self):
        report = json.loads((e.HERE/"enclosure.json").read_text())
        self.assertEqual(len(report["readings"]), len(fixtures()))
        for f, row in zip(fixtures(), report["readings"], strict=True):
            self.assertEqual(row["stationary_compact_shell_probe_dimension"], 18)
            self.assertEqual(row["first_different_ramsey_moment_order"], 9)
            self.assertEqual(row["ramsey_coefficient_before_minus_i_to_order"], "-1/46448640")
            self.assertEqual(row["first_contact_free_power_and_edge_count"][0], [4, 2])
            self.assertEqual(row["board"], f.board)
            self.assertEqual(row["footprint"], f.footprint)
            for name, (inside, outside) in row["exposure_six_y_counts_inside_outside"].items():
                self.assertEqual(sum(inside), e.SHOTS)
                self.assertEqual(sum(outside), e.SHOTS)
                contrast = (inside[0]-outside[0])/e.SHOTS
                radius = report["inside_minus_outside_99_percent_radius_upper"]
                if name == "native":
                    self.assertGreater(contrast, radius)
                else:
                    self.assertLessEqual(abs(contrast), radius)
