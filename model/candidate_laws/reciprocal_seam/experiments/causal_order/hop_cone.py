"""Test an exact hop-distance cone on the primary observer records.

Place p/i at owner i and s/i/j at the midpoint of its gateway. One incidence
edge spans half a hop. Use longest authenticated-parent-chain length as the
candidate time coordinate, then test every pair at increasing height.
"""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx


def measure(arm):
    events = arm["events"]
    places = nx.Graph()
    places.add_nodes_from(events)
    for event in events:
        if event.startswith("s/"):
            _, a, b = event.split("/")
            places.add_edges_from(((event, f"p/{a}"), (event, f"p/{b}")))
    if not nx.is_connected(places) or set(places) != set(events):
        raise ValueError("Incomplete native incidence graph")
    order = nx.DiGraph()
    order.add_nodes_from(events)
    order.add_edges_from(arm["material_enrollment_covers"])
    height = {}
    for child in nx.topological_sort(order):
        height[child] = max((height[parent]+1 for parent in order.predecessors(child)), default=0)

    lower = upper = None
    missed_ancestors = extra_pairs = compared = 0
    for a in sorted(events):
        descendants = nx.descendants(order, a)
        for b, half_hops in nx.single_source_shortest_path_length(places, a).items():
            dt = height[b] - height[a]
            if dt <= 0:
                continue
            compared += 1
            slope = Fraction(half_hops, 2 * dt)
            witness = {"earlier_height_event": a, "later_height_event": b,
                       "half_hops": half_hops, "height_difference": dt}
            if b in descendants:
                if lower is None or slope > lower[0]:
                    lower = slope, witness
                missed_ancestors += slope > 1
            else:
                if upper is None or slope < upper[0]:
                    upper = slope, witness
                extra_pairs += slope <= 1
    if lower is None or upper is None:
        raise ValueError("Both ancestry and increasing-height nonancestry are needed for this test")
    return {
        "events": len(height), "increasing_height_pairs": compared, "maximum_height": max(height.values()),
        "inclusive_minimum_speed_for_ancestors": str(lower[0]), "ancestor_witness": lower[1],
        "exclusive_maximum_speed_for_nonancestors": str(upper[0]), "nonancestor_witness": upper[1],
        "positive_speed_satisfies_both": max(0, lower[0]) < upper[0],
        "one_hop_per_height_missed_ancestors": missed_ancestors,
        "one_hop_per_height_extra_ordered_pairs": extra_pairs,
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
        "test": "On the common primary menu, require ancestry iff gateway distance is at most v times the positive authenticated height difference. Distinct events at equal height have distinct graph positions. Search all positive v in hops per unit height using exact rational inequalities.",
        "scope": "This tests a proposed graph metric and ordering coordinate for exact agreement with this menu's actual authenticated reads. The native clock does not calibrate height; these records do not exhaust all possible signals between observers. The test does not address alternate placements or a continuum limit.",
        "arms": {name: measure(arm) for name, arm in arms.items()},
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
