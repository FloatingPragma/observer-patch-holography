"""Check the charge projection and the held shell reader against an exact radial control."""

from fractions import Fraction
import unittest

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_20 import camera_shells as study


def reciprocal_shells():
    # Adjacent layers at hops r and r+1 form K(r,r+1). The unit flux
    # crosses r(r+1) equivalent seams and drops 1/r - 1/(r+1) per layer.
    shells = [[0]]
    start = 1
    for hop in range(1, 13):
        shells.append(list(range(start, start + hop)))
        start += hop
    graph = nx.Graph()
    graph.add_edges_from((p, q) for left, right in zip(shells, shells[1:]) for p in left for q in right)
    distance = {p: hop for hop, shell in enumerate(shells) for p in shell}
    charge = {0: -1, **dict.fromkeys(shells[-1], Fraction(1, len(shells[-1])))}
    return graph, distance, charge


class ShellVoltageTest(unittest.TestCase):
    def test_exact_inverse_hop_control_and_reversed_source(self):
        graph, distance, charge = reciprocal_shells()
        for sign in (-1, 1):
            potential = study.grounded_potential(graph, 0, {p: sign*q for p, q in charge.items()})
            means = {}
            for hop in range(1, 13):
                readings = [v for p, v in potential.items() if distance[p] == hop]
                exact = sign * (2 - Fraction(1, hop))
                self.assertEqual(set(readings), {exact})
                means[hop] = sum(readings) / len(readings)
            for hop in (9, 10, 11):
                self.assertEqual(study.inverse_fit(means, hop), means[hop])

    def test_moving_the_voltage_reference_preserves_every_drop(self):
        graph, _, charge = reciprocal_shells()
        source = study.grounded_potential(graph, 0, charge)
        reference = study.grounded_potential(graph, max(graph), charge)
        for a, b in graph.edges:
            self.assertEqual(source[a] - source[b], reference[a] - reference[b])

    def test_all_held_shells_and_matched_reference(self):
        outer, inner, smaller = study.result()["panels"]
        self.assertEqual(inner["reference_sites"], smaller["reference_sites"])
        self.assertEqual((len(outer["reference_sites"]), len(inner["reference_sites"])), (52, 30))
        self.assertEqual([sum(row["stations"] for row in p["shells"]) for p in (outer, inner, smaller)],
                         [894, 894, 402])
        held = [row for row in outer["shells"] if "inverse_prediction" in row]
        self.assertEqual([r["hop"] for r in held], list(range(9, 18)))
        self.assertTrue(all(r["observed_minus_prediction"] > 2400 for r in held))
        self.assertEqual(held[-1]["observed_minus_prediction"], 134340)
