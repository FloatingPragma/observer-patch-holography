"""Test whether one curvature scale can explain two authenticated surveys."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import pi
from pathlib import Path

from model.executable_model.carrier import federation

from . import measure


RECEIPT = Path(__file__).with_name("curved-rod.json")
PRIOR = measure.HERE / "records.json"


def constraint(ranges):
    distances = dict(zip(combinations(range(4), 2), ranges, strict=True))
    a, b = max(distances, key=distances.get)
    diameter = distances[a, b]
    u, v = sorted(set(range(4)) - {a, b})

    def d(i, j):
        return distances[min(i, j), max(i, j)]

    assert d(a, u) + d(u, b) == d(a, v) + d(v, b) == diameter
    collinear = abs(d(a, u) - d(a, v))
    assert d(u, v) > collinear
    return {
        "longest_pair": [a, b],
        "distance": diameter,
        "intermediate_points": [u, v],
        "unique_geodesic_separation": collinear,
        "observed_separation": d(u, v),
        "necessary_spherical_radius_times_pi": diameter,
    }


def witness(graph, origin, skip):
    tree = measure.shortest_routes(graph, origin)
    distance = {origin: 0}
    for site, previous in tree.items():
        if previous is not None:
            distance[site] = distance[previous] + 1
    candidates = sorted(
        (d, site)
        for site, d in distance.items()
        if 1 < d <= measure.RADIUS // 2 and d != skip
    )
    for diameter, end in candidates:
        other_tree = measure.shortest_routes(graph, end)
        other_distance = {end: 0}
        for site, previous in other_tree.items():
            if previous is not None:
                other_distance[site] = other_distance[previous] + 1
        mids = sorted(
            site
            for site, d in distance.items()
            if 0 < d < diameter and d + other_distance[site] == diameter
        )
        for u, v in combinations(mids, 2):
            separation = (
                len(measure.path_to(u, v, measure.shortest_routes(graph, u))) - 1
            )
            if abs(distance[u] - distance[v]) < separation <= diameter:
                return origin, end, u, v
    raise ValueError("No held quartet in the certified local graph")


def run(usb, pilot, topology, long_center):
    initial = json.loads(PRIOR.read_text())
    board = federation(2)
    old320 = measure.graph(
        range(board.cells), [(divmod(a, 12), divmod(b, 12)) for a, b in board.external]
    )
    graph13, provenance13 = measure.level13(usb)
    graph202, center, provenance202 = measure.level202(pilot, topology, long_center)
    assert provenance13 == initial["level13_input"]
    assert provenance202 == initial["level202_input"]
    results = {}
    for level, graph in ((2, old320), (13, graph13), (202, graph202)):
        original = initial["cohorts"][str(level)]
        primary = constraint(original["half_return_ticks"])
        origin = tuple(original["sites"][0])
        if level == 202:
            assert origin[0] == center
        selected = witness(graph, origin, primary["distance"])
        observed = measure.quartet(graph, selected, level + 900)
        secondary = constraint(observed["half_return_ticks"])
        assert primary["distance"] != secondary["distance"]
        results[level] = {
            "original_necessary_conditions": primary,
            "held_necessary_conditions": secondary,
            "held_count_bank": observed,
        }
    return {
        "prior_survey_sha256": sha256(PRIOR.read_bytes()).hexdigest(),
        "clock": "commissioned authenticated half-return ticks",
        "same_origin_survey": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("usb", "pilot", "topology", "long_center"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    answer = run(opts.usb, opts.pilot, opts.topology, opts.long_center)
    content = json.dumps(answer, separators=(",", ":")) + "\n"
    if opts.write:
        RECEIPT.write_text(content)
    elif content != RECEIPT.read_text():
        raise ValueError("Curved range comparison differs from its receipt")
    for level, record in answer["same_origin_survey"].items():
        first, second = (
            record[key]["distance"]
            for key in ("original_necessary_conditions", "held_necessary_conditions")
        )
        print(
            f"Level {level} forces disjoint spherical radii {first / pi:.6f} and {second / pi:.6f}"
        )
