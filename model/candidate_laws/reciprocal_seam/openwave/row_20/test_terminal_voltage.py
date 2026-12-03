"""Compare the voltage reader with a complete enumeration of a small circuit."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import json

import networkx as nx
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_20 import terminal_voltage as study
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


def test_archived_idle_return_is_distinct_from_holding_the_outward_swap():
    cases = json.loads(study.INPUTS.read_bytes())
    case = next(c for c in cases if (c["run"], c["tag"]) == ("level202-r2582", "upper_z"))
    catalogue = json.loads((study.CATALOGUES / (case["run"] + ".json")).read_bytes())
    entry = catalogue["weak_branches"]["upper_z"]["representative"]
    record = study.verify_terminal(case, entry, int(catalogue["address_base"]))
    a, b, receiver = record["source_partner_receiver"]
    graph = nx.Graph()
    graph.add_edges_from((p, q) for p, q, rank, *_ in case["gateways"] if rank is not None)
    graph = graph.subgraph(nx.node_connected_component(graph, a))
    faces = study.enrolled_hexagons({p: set(graph[p]) for p in graph})
    phi = calibrate(graph, receiver, b)
    _, _, _, control = study.prepare(graph, faces, case, record, phi)
    assert control["sharp_herald_at_source_in_archive_idle_cohort"] == "lower"
    assert control["archive_source_link_thirds"] == [0, 4, 0]
    assert control["archive_receiver_link_thirds"] == [0, -4, 0]
    before, held, returned = map(Fraction, control["upper_minus_lower_voltage_thirds"])
    assert before == returned and held > returned
    assert before == 3 * (phi[a] - phi[b]) and held == 3 * (phi[receiver] - phi[b])
    # Substituting this catalogue's upper-Z material sign for the separately
    # measured lower electric herald would predict a one-third outgoing shift.
    case["terminals"][0]["electric"][6] = 0
    with pytest.raises(ValueError, match="Sharp idle link changes"):
        study.prepare(graph, faces, case, record, phi)
