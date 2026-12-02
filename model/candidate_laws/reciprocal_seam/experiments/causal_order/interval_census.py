"""Count every interval in each primary read-from order and verify fork/join detection.

From this directory run python -B interval_census.py. The default graph and audit
come from replay.py. Specify --output to choose another destination.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

import networkx as nx


HERE = Path(__file__).resolve().parent


def census(order):
    closure = nx.transitive_closure_dag(order)
    before = {event: set(closure.predecessors(event)) for event in closure}
    after = {event: set(closure.successors(event)) for event in closure}
    interior_counts = Counter()
    fractions = Counter()
    nonlinear = boolean_diamonds = 0
    examples = {}
    for first, last in sorted(closure.edges()):
        middle = before[last] & after[first]
        interior_counts[len(middle)] += 1
        examples.setdefault(len(middle), [first, sorted(middle), last])
        unrelated = sum(b not in after[a] and a not in after[b] for a, b in combinations(middle, 2))
        nonlinear += unrelated > 0
        boolean_diamonds += len(middle) == 2 and unrelated == 1
        all_pairs = comb(len(middle) + 2, 2)
        fractions[str(Fraction(all_pairs - unrelated, all_pairs))] += 1
    closed_counts = {1: len(order)}
    closed_counts.update({size + 2: count for size, count in interior_counts.items()})
    if interior_counts[0] != nx.transitive_reduction(order).number_of_edges():
        raise ValueError("The empty strict interiors must be exactly the covering pairs")
    # By Dilworth, the width is n minus the size of a maximum matching in the
    # bipartite graph of strict comparability on two copies of the event set.
    pair_graph = nx.Graph()
    left = {(name, 0) for name in order}
    pair_graph.add_nodes_from(left)
    pair_graph.add_nodes_from((name, 1) for name in order)
    pair_graph.add_edges_from(((a, 0), (b, 1)) for a, b in closure.edges())
    matching = nx.algorithms.bipartite.maximum_matching(pair_graph, top_nodes=left)
    return {
        "events": len(order),
        "distinct_comparable_endpoint_pairs": closure.number_of_edges(),
        "distinct_incomparable_pairs": comb(len(order), 2) - closure.number_of_edges(),
        "strict_interior_size_counts_for_distinct_endpoints": dict(sorted(interior_counts.items())),
        "closed_interval_size_counts_including_equal_endpoints": dict(sorted(closed_counts.items())),
        "max_strict_interior": max(interior_counts, default=0),
        "max_closed_size": max(closed_counts),
        "nonchain_intervals": nonlinear,
        "four_element_boolean_intervals": boolean_diamonds,
        "proper_interval_ordering_fraction_counts": dict(fractions),
        "whole_order_fraction": str(Fraction(closure.number_of_edges(), comb(len(order), 2))),
        "height_layer_sizes": [len(nodes) for nodes in nx.topological_generations(order)],
        "minimal_events": sum(not before[x] for x in closure),
        "maximal_events": sum(not after[x] for x in closure),
        "maximum_antichain": len(order) - len(matching) // 2,
        "example_per_strict_interior_size": examples,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graph", type=Path, default=HERE / "primary_orders.json.gz")
    parser.add_argument("--audit", type=Path, default=HERE / "audit.json")
    parser.add_argument("--output", type=Path, default=HERE / "interval_census.json")
    args = parser.parse_args()
    raw = gzip.decompress(args.graph.read_bytes())
    signature = sha256(raw).hexdigest()
    audit = json.loads(args.audit.read_text())
    if signature != audit["uncompressed_graph_sha256"]:
        raise ValueError("Graph differs from the audited primary orders")
    arms = {}
    for arm, data in json.loads(raw).items():
        graph = nx.DiGraph()
        graph.add_nodes_from(data["events"])
        graph.add_edges_from(data["material_enrollment_covers"])
        stats = census(graph)
        reconstructed = audit["arms"][arm]["read_from"]
        if (stats["distinct_comparable_endpoint_pairs"] != reconstructed["strict_ordered_pairs"]
                or stats["events"] != reconstructed["events"]):
            raise ValueError("Interval endpoints do not reproduce the authenticated order")
        arms[arm] = stats
    # Structural calibration using the four-event order of the Boolean diamond.
    control = census(nx.DiGraph([("input", "left"), ("input", "right"),
                                 ("left", "answer"), ("right", "answer")]))
    if (control["four_element_boolean_intervals"] != 1 or control["nonchain_intervals"] != 1
            or control["proper_interval_ordering_fraction_counts"].get("5/6") != 1):
        raise ValueError("Fork/join control was not recovered")
    result = {
        "release": audit["release"],
        "uncompressed_graph_sha256": signature,
        "relation": "The authenticated primary material and enrollment order. Each distinct comparable endpoint pair defines one proper interval. Equal endpoints each give one singleton closed interval.",
        "ordering_fraction": "Strict comparable pairs divided by all unordered pairs of distinct elements of each closed interval. Singleton fractions are undefined. The whole-order fraction is descriptive only. The four-dimensional limit theorem concerns growing, contained timelike intervals with calibrated count-volume and causal-order convergence.",
        "primary_batch_bound": "Each nonterminal seam in a read-from chain must write a home load. Only strict formations write loads and they turn the two extrema into singles. Each home therefore takes part in at most one strict write. A preparation can supply an interior writer only at its own home. With the same one-batch event menu every interval has at most one interior event, at every sphere level.",
        "arms": arms, "boolean_diamond_control": control,
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
