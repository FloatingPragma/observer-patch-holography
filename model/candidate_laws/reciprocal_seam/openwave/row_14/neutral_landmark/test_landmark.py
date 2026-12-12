"""Additional detector controls and independent checks on the finite record."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from math import exp, pi
import unittest

import networkx as nx
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_14.neutral_landmark import measure


@pytest.mark.collider
class TestComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = json.loads((measure.HERE / "readings.json").read_text())
        cls.data = measure.source.twin.columns(None)
        edges = json.loads((measure.HERE.parent /
                            "partner_profile/readings.json").read_text())["surveys"]["level1"]
        cls.edges = list(map(tuple, edges))
        cls.graph = nx.Graph(cls.edges)

    def test_common_zero(self):
        # Orthogonal solution of the full singular network. No grounding and
        # no detector means from the tree calculation enter this check.
        D = np.zeros((80, len(self.edges)))
        for e, (i, j) in enumerate(self.edges):
            D[i, e], D[j, e] = 1., -1.
        releases = json.loads((measure.ROW13 / "uniform_release/readings.json").read_text())
        for row in self.record["comparisons"]:
            sites = row["layout"]
            probe = sites[-1]
            delta = np.full(80, -3/80)
            delta[probe] += 3
            reference = row["energy"]["reference"]
            j = np.array([float(F(x, reference["divisor"]))
                          for x in reference["signed_sum_thirds"]])
            actual = np.linalg.lstsq(D, delta, rcond=None)[0]
            np.testing.assert_allclose(j, actual, atol=1e-12)
            avg = np.zeros(80)
            avg[sites[:9]] = 1/3
            avg[probe] = -3
            e = np.linalg.lstsq(D, avg, rcond=None)[0]
            (original,) = [r for r in releases["outcomes"] if
                           r["layout"] == sites and r["charge"] == 1]
            result = float(F(original["released_work"])) + (2*e @ actual + actual @ actual)/18
            self.assertAlmostEqual(result, float(F(row["energy"]["corrected_positive_work"])))

    def test_single_swap_at_the_tag(self):
        # Put one actual booked exchange of the first two ring stations in
        # the travelled arm. Its overlap with idle is now 1 exactly at d=1.
        swap = self.data["exchange"]
        ring = self.record["apparatus"]["ring"]
        self.assertIn((min(ring[0], ring[1]), max(ring[0], ring[1])), self.edges)
        accepted = []
        for d in range(len(ring)):
            x = [0]*len(ring)
            x[d] = 4
            (op,) = swap[x[0]][x[1]]
            x[:2] = op["left"], op["right"]
            if x[0] == 4 and op["changeThirds"] == 0:
                accepted.append(d)
        self.assertEqual(accepted, [1])
        for row in self.record["comparisons"]:
            original = row["neutral_then_positive"][0]
            sites = row["layout"][:9]
            # Reconstruct the signed coincidence directly from all placements.
            value = 0
            for a, b, c, u in product(range(3), repeat=4):
                loads = [1]*9
                for k, v in enumerate([a, b, c]):
                    loads[3*k+v] = 4 if k == u else 5
                address = sites[loads.index(4)]
                for j, k in enumerate(loads):
                    if nx.shortest_path_length(self.graph, address, sites[j]) in accepted:
                        value += swap[0][k][0]["changeThirds"]
            self.assertEqual(F(value, 3*81), F(original["exact_meter_e"][1]))

    def test_fourier_readout(self):
        # Direct complex phase sum using exact cuts in place of the two
        # exchange programs. Every predicted momentum bin must agree.
        for row in self.record["comparisons"]:
            for result in row["neutral_then_positive"]:
                direct = np.array(list(map(float, map(F, result["direct_cut_e"]))))
                bins = result["pointer_banks"]
                m = len(direct)
                modes = np.exp(-2j*pi*np.outer(np.arange(m), np.arange(m))/m) @ direct
                def signed(bank):
                    p = np.array(bins[bank]["probabilities"])
                    return p[:, 0]-p[:, 1]
                observed = 81*m/result["upper_count"] * (
                    signed("colour")-signed("lower") -
                    1j*(signed("colour90")-signed("lower90")))
                np.testing.assert_allclose(modes, observed, atol=1e-9)
                self.assertGreater(np.max(abs(modes)), 0.2)
                if result["upper_count"] == 1:
                    self.assertTrue(all(not F(x) for x in result["independent_landmark_e"]))

    def test_tree_route_cancel(self):
        # Exhaust all spanning trees on a cycle with a chord. The average
        # current is curl free while a single deterministic route is not.
        graph = nx.cycle_graph(5)
        graph.add_edge(1, 4)
        edges = sorted(graph.edges)
        D = np.zeros((5, len(edges)))
        for k, (i, j) in enumerate(edges):
            D[i, k], D[j, k] = 1, -1
        rows = []
        for group in combinations(edges, 4):
            if not nx.is_tree(nx.Graph(group)) or len(nx.Graph(group)) != 5:
                continue
            path = nx.shortest_path(nx.Graph(group), 0, 2)
            pairs = set(zip(path, path[1:]))
            rows.append([int((a, b) in pairs)-int((b, a) in pairs) for a, b in edges])
        exact = np.linalg.lstsq(D, [1, 0, -1, 0, 0], rcond=None)[0]
        np.testing.assert_allclose(np.mean(rows, axis=0), exact, atol=1e-12)
        self.assertGreater(np.linalg.norm(exact-rows[0]), .1)

    def test_sampling(self):
        self.assertLess(2*16*11*exp(-(2**30)*0.00015**2/2), .002)
        for row in self.record["comparisons"]:
            for record in row["neutral_then_positive"]:
                direct = np.array(list(map(float, map(F, record["direct_cut_e"]))))
                counts = np.array(record["from_simulated_counts_e"])
                self.assertLess(np.max(abs(counts-direct)), .0486/record["upper_count"])
