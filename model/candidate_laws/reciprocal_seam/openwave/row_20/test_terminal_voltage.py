"""Compare the voltage reader with a complete enumeration of a small circuit."""

from collections import Counter
from fractions import Fraction
from itertools import combinations

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_20.terminal_voltage import calibrate, launch_probabilities


def test_tree_paths_recover_each_contact_weight_and_full_detector_law():
    graph = nx.Graph()
    graph.add_edges_from([(0, 1), (1, 2), (2, 3), (3, 0), (1, 3), (3, 4)])
    receiver, source, partner = 0, 1, 2
    phi = calibrate(graph, receiver, partner)
    totals, outcomes = Counter(), Counter()
    for edges in combinations(graph.edges, len(graph) - 1):
        tree = nx.Graph()
        tree.add_nodes_from(graph)
        tree.add_edges_from(edges)
        if not nx.is_tree(tree):
            continue
        path = nx.shortest_path(tree, receiver, partner)
        route = list(zip(path, path[1:]))
        outcomes[3 * sum(edge in ((0, 1), (1, 2)) for edge in route)] += 1
        for p, q in route:
            totals[min(p, q), max(p, q)] += 1 if p < q else -1
    trees = sum(outcomes.values())
    for p, q in graph.edges:
        assert Fraction(totals[min(p, q), max(p, q)], trees) == phi[min(p, q)] - phi[max(p, q)]
    expected = tuple(Fraction(outcomes[x], trees) for x in (0, 3, 6))
    assert all(expected)
    assert launch_probabilities(graph, receiver, source, partner, phi) == expected
    reversed_phi = calibrate(graph, partner, receiver)
    assert all(phi[p] - phi[q] == reversed_phi[q] - reversed_phi[p] for p, q in graph.edges)
