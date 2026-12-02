"""Test exact flat order embeddings of observer 0's version-four causal diamond."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....experiments.causal_order.flat_embedding import verify


HERE = Path(__file__).resolve().parent


def depth_ambiguity(source, events, coords, owners, central, peers):
    """Vary one station's depth while keeping the archive's pairwise order fixed."""
    selected = peers[0]
    moved = np.array([owners[i] == owners[selected] for i in events])
    # A cross-station interval changes by -h² if exactly one endpoint moves.
    # Every already spacelike interval stays spacelike. Timelike cross pairs
    # give an exact open interval of depths with unchanged strict comparisons.
    first, second = zip(*[(i, j) for i, j in combinations(events, 2) if moved[i] != moved[j]])
    differences = coords[list(first)] - coords[list(second)]
    intervals = differences[:, 0]**2 - np.sum(differences[:, 1:]**2, axis=1)
    bound = int(intervals[intervals > 0].min())
    h = 40  # Example with easy-to-compare ranges in this supplied chart.
    if h*h >= bound:
        raise ValueError("Proposed depth exceeds the sign-preserving interval")
    points = np.column_stack((coords, moved.astype(int) * h))
    audit = verify(source, events, points)
    rays = points[peers, 1:] - points[central, 1:]
    determinant = int(np.dot(rays[0], np.cross(rays[1], rays[2])))
    if determinant == 0:
        raise ValueError("Four first-version stations still lie in a plane")
    return {
        "owner_given_nonzero_z": owners[selected], "which_events_move": "All events of this owner.",
        "strict_order_preserved_for_z_squared_less_than": bound,
        "chosen_z_chart_units": h,
        "spatial_determinant_of_three_first_version_rays": determinant,
        "squared_center_to_moved_range_on_planar_chart": int(rays[0, :2] @ rays[0, :2]),
        "squared_center_to_moved_range_on_raised_chart": int(rays[0] @ rays[0]),
        "all_pair_check_for_nonplanar_placement": audit,
        "scope": "Alternative mathematical placements for the order comparison only. Neither z nor the predicted ranges are measured by these records.",
    }


def motion_ambiguity(source, events, coords, nodes, home, landmark):
    """Compare relative rest and travel at identical proper-time increments."""
    # 101² - 20² = 99². Using this ratio keeps the central proper time
    # equal in the rest and travel placements, with integer coordinates.
    points = np.column_stack((99 * coords, np.zeros(len(events), dtype=int)))
    home_events = [n["index"] for n in nodes if n["owner_offset"] == home]
    points[home_events, 3] = 4000
    moving = points.copy()
    versions = np.array([nodes[i]["version"] for i in home_events])
    moving[home_events, 0] = 10100 * versions
    moving[home_events, 3] = 4000 - 2000 * versions
    runs = {}
    for label, placement in (("fixed", points), ("travelling", moving)):
        steps = np.diff(placement[home_events], axis=0)
        proper_squared = steps[:, 0]**2 - np.sum(steps[:, 1:]**2, axis=1)
        if not np.all(proper_squared == 9900**2):
            raise ValueError("The central clock differs between placements")
        # The landmark stays fixed in this chart, so its position at each
        # central timestamp is the same as at its first recorded event.
        offsets = placement[home_events, 1:] - placement[landmark, 1:]
        runs[label] = {
            "central_coordinates_t_x_y_z": placement[home_events].tolist(),
            "central_squared_proper_duration_per_step": int(proper_squared[0]),
            "squared_ranges_in_landmark_rest_frame": np.sum(offsets**2, axis=1).tolist(),
            "exact_order_check": verify(source, events, placement),
        }
    return {
        "chart_units_per_previous_certificate_unit": 99,
        "landmark_owner_offset": nodes[landmark]["owner_offset"],
        "placements": runs,
        "scope": "All landmarks stay at the same fixed positions in both charts. Observer 0 starts at the same event. The candidate trajectories preserve the entire 19-event order and the same assigned central proper durations. These are competing predictions for relative motion, with no measured proper range assumed.",
    }


def analyze(receipt):
    display = receipt["display"]
    home = receipt["center_offset"]
    nodes = display["nodes"]
    owners = {node["index"]: node["owner_offset"] for node in nodes}
    events = [node["index"] for node in nodes]
    graph = nx.DiGraph()
    graph.add_nodes_from(events)
    graph.add_edges_from(display["covers"])
    first = {node["index"] for node in nodes if node["version"] == 1}
    central, = [i for i in first if owners[i] == home]
    peers = sorted(first - {central}, key=owners.get)
    if len(peers) != 3 or any(first & nx.ancestors(graph, i) for i in first):
        raise ValueError("The four version-one events must form an antichain")

    witnesses = []
    for peer in peers:
        later, = [node["index"] for node in nodes
                  if node["version"] == 2 and node["owner_offset"] == owners[peer]]
        past = sorted(nx.ancestors(graph, later) & first)
        if set(past) != {central, peer}:
            raise ValueError("Expected one two-event intersection with the antichain")
        witnesses.append({"later_event": later, "predecessors_on_antichain": past})

    # Give the three branches separated planar directions. At version two,
    # the events with a single parent go farther out on that parent's branch.
    # Every proposed coordinate is independently checked against every pair.
    branches = dict(zip((owners[p] for p in peers), [(75, 0), (-38, 65), (-38, -65)], strict=True))
    positions = {home: (0, 0), **branches}
    for peer in peers:
        outer = sorted(i for i in graph.successors(peer) if owners[i] not in positions)
        if len(outer) > 2 or any(set(graph.predecessors(i)) != {peer} for i in outer):
            raise ValueError("Unexpected outer reading on a three-port branch")
        x, y = positions[owners[peer]]
        for sign, i in zip((-1, 1)[:len(outer)], outer, strict=True):
            positions[owners[i]] = (2*x - sign*round(y/10), 2*y + sign*round(x/10))
    coordinates = np.array([[100*node["version"], *positions[node["owner_offset"]]] for node in nodes])
    source = {"events": events, "material_enrollment_covers": display["covers"]}
    audit = verify(source, events, coordinates)
    lifted = np.column_stack((coordinates, np.zeros(len(events), dtype=int)))
    if verify(source, events, lifted) != audit:
        raise ValueError("The zero-coordinate lift must preserve the planar intervals")
    return {
        "source_order_uncompressed_sha256": receipt["order_uncompressed_json_sha256"],
        "domain": display["scope"],
        "events_in_coordinate_order": [[n["owner_offset"], n["version"]] for n in nodes],
        "flat_one_space_one_time_obstruction": {
            "antichain": sorted(first), "common_predecessor_on_antichain": central,
            "two_predecessor_intersections": witnesses,
            "argument": "On a spacelike antichain in 1+1 Minkowski space, increasing t+x orders t-x decreasingly. The past cone of any one event intersects the antichain in a contiguous segment in this ordering. The three recorded two-element segments require the same central member to be adjacent to three distinct members. A linear ordering allows at most two.",
        },
        "flat_two_space_one_time_coordinates_t_x_y": coordinates.tolist(),
        "exact_all_pair_check": audit,
        "flat_three_space_one_time_witness": "Append z=0 to every verified point.",
        "nonplanar_order_witness": depth_ambiguity(source, events, coordinates, owners, central, peers),
        "relative_motion_witness": motion_ambiguity(source, events, coordinates, nodes, home, peers[0]),
        "scope": "The coordinates and unit speed are supplied to test whether the finite order admits a representation. Proper clocks, distances, volume sampling and propagation were not fitted or measured in this test.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = analyze(json.loads((HERE / "observer-past.json").read_text()))
    if args.verify:
        if result != json.loads((HERE / "order-geometry.json").read_text()):
            raise ValueError("The exact order-geometry result differs from the stored receipt")
    else:
        print(json.dumps(result, indent=2))
