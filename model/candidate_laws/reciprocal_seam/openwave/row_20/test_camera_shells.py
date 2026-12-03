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

    def test_three_shell_reader_nulls_inverse_profiles_and_resolves_signed_perturbations(self):
        graph, distance, _ = reciprocal_shells()
        hops = (9, 10, 11)
        shells = {hop: [p for p, r in distance.items() if r == hop] for hop in hops}
        coefficients, weights = study.three_shell_meter(graph, 0, shells, hops)
        self.assertEqual(sum(coefficients), 0)
        self.assertEqual(sum(c / r for c, r in zip(coefficients, hops, strict=True)), 0)
        for bump in (-1, 0, 1):
            # The arbitrary source value also cancels from the shell comparison.
            phi = {p: 7 - Fraction(5, r) + bump * (r == 10) if r else 13 for p, r in distance.items()}
            read = sum(weight * (phi[p] - phi[q]) for (p, q), weight in weights.items())
            self.assertEqual(read, bump)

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
        witness = outer["held_shape_test"]
        self.assertEqual(witness["hops"], [9, 13, 17])
        self.assertEqual(witness["signed_shell_weights"], ["-9/26", "1", "-17/26"])
        bound = Fraction(witness["any_inverse_hop_max_error_at_least"])
        self.assertEqual(Fraction(witness["exact_field_contrast"]), -2 * bound)
        self.assertGreater(bound, Fraction(15781, 10**6))
        for single_held_shell in (inner, smaller):
            self.assertNotIn("held_shape_test", single_held_shell)
