"""Test an exact flat 1+1 spacetime embedding on a finite suborder.

Run from RER with python -B -m model.candidate_laws.reciprocal_seam.experiments.causal_order.flat_one_space
and the primary graph archive path, followed by --output PATH.
"""
import argparse
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import networkx as nx


OWNERS = (0, 64, 48, 32, 16)


def obstruction(arm):
    graph = nx.DiGraph()
    graph.add_nodes_from(arm["events"])
    graph.add_edges_from(arm["material_enrollment_covers"])
    if not nx.is_directed_acyclic_graph(graph):
        raise ValueError("The archived order contains a cycle")
    roots = [f"p/{owner}" for owner in OWNERS]
    if any(nx.has_path(graph, left, right) or nx.has_path(graph, right, left)
           for left, right in combinations(roots, 2)):
        raise ValueError("The five preparations must be mutually incomparable")

    selections = {}
    for left, right in zip(OWNERS, OWNERS[1:] + OWNERS[:1], strict=True):
        a, b = sorted((left, right))
        read = f"s/{a}/{b}"
        selected = nx.ancestors(graph, read).intersection(roots)
        if selected != {f"p/{a}", f"p/{b}"}:
            raise ValueError(f"The restricted past of {read} differs from the cycle pair")
        selections[read] = sorted(selected)

    # On a spacelike antichain in 1+1, increasing t+x orders t-x
    # decreasingly. Among the antichain any one past cone is therefore
    # a contiguous segment. In a two-point segment the neighbours touch.
    cycle_pairs = {frozenset(pair) for pair in selections.values()}
    histogram = {}
    for ordering in permutations(roots):
        neighbours = {frozenset(pair) for pair in zip(ordering, ordering[1:])}
        successes = len(neighbours & cycle_pairs)
        histogram[successes] = histogram.get(successes, 0) + 1
    if max(histogram) != 4 or sum(histogram.values()) != 120:
        raise ValueError("Unexpected linear adjacency census")
    return {
        "antichain": roots, "restricted_past_of_seams": selections,
        "linear_orders_by_number_of_realized_adjacent_pairs": dict(sorted(histogram.items())),
        "required_pairs": len(cycle_pairs), "linear_orders_realizing_all_pairs": histogram.get(5, 0),
        "exact_flat_1_plus_1_order_embedding_exists": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphs", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raw = gzip.decompress(args.graphs.read_bytes())
    arms = json.loads(raw)
    result = {
        "input_uncompressed_sha256": sha256(raw).hexdigest(),
        "premise": "An exact Minkowski order embedding must preserve and reflect causal order. In flat 1+1 its future cone is coordinatewise increase in u=t+x and v=t-x. Use units in which the null speed is one.",
        "argument": "On this five-event antichain, u increases exactly when v decreases. Otherwise two roots would be comparable. The predecessors of any single event among these roots form the intersection of a prefix in u and a suffix in u, hence a contiguous segment. Each of the five two-root segments would require a distinct adjacency in one linear ordering of the five roots. Every such ordering has only four adjacencies.",
        "scope": "This obstruction applies to an exact global order embedding into ordinary flat Minkowski 1+1 with arbitrary real event positions and times. It leaves curved geometries, different spatial topologies, approximate coarse descriptions and higher-dimensional embeddings to their own tests.",
        "arms": {name: obstruction(arm) for name, arm in arms.items()},
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
