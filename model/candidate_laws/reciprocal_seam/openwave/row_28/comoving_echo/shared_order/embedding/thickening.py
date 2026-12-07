"""Test the smooth chamber-and-cylinder construction on every pair of four native pasts."""

import argparse
from collections import deque
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

from .. import measure as native

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "thickening.json"


def graph_distances(links):
    neighbours = {e: set(prev) for e, prev in links.items()}
    for e, prev in links.items():
        for p in prev:
            neighbours[p].add(e)
    distances = {}
    for source in links:
        dist = {source: 0}
        queue = deque([source])
        while queue:
            here = queue.popleft()
            for peer in neighbours[here]:
                if peer not in dist:
                    dist[peer] = dist[here] + 1
                    queue.append(peer)
        assert len(dist) == len(links)
        distances[source] = dist
    return distances


def comparison(events, views, order, distances):
    counts = {"timelike": 0, "spacelike": 0}
    margins = {}
    extra = []
    lost = []
    cross = 0
    for left, right in combinations(sorted(events), 2):
        a, b = sorted((left, right), key=lambda e: (e[1], e[0]))
        rank_gap = b[1] - a[1]
        assert 0 <= rank_gap <= 8 and b not in order[a]
        d = distances[a][b]
        # Multiply all lengths by 16. Smooth-metric distances are enclosed
        # in [16d,17d]. Strict gaps certify the sign for every allowed chamber.
        flight = 18 * rank_gap
        if 17 * d < flight:
            sign, gap = "timelike", flight - 17 * d
        else:
            assert 16 * d > flight, (a, b, d, flight)
            sign, gap = "spacelike", 16 * d - flight
        counts[sign] += 1
        if sign not in margins or gap < margins[sign]["sixteenths"]:
            margins[sign] = {
                "sixteenths": gap,
                "events": [a, b],
                "graph_distance": d,
                "rank_gap": rank_gap,
            }
        together = any(a in view and b in view for view in views)
        if not together:
            cross += 1
            assert a not in order[b]
        credited = a in order[b]
        if credited and sign == "spacelike":
            lost.append([a, b])
        if not credited and sign == "timelike":
            extra.append([a, b])
    return dict(
        events=len(events),
        pairs=sum(counts.values()),
        **counts,
        cross_view_pairs=cross,
        certified_margins=margins,
        causal_comparisons_added=extra,
        causal_comparisons_lost=lost,
    )


def dimension_test(shared, order):
    chart_file = native.ORDER.with_name("order-geometry.json")
    raw = chart_file.read_bytes()
    chart = json.loads(raw)
    labels = list(map(tuple, chart["events_in_coordinate_order"]))
    assert set(labels) <= shared
    coords = chart["flat_two_space_one_time_coordinates_t_x_y"]
    interior = 0
    for i, j in combinations(range(len(labels)), 2):
        t, x, y = (b - a for a, b in zip(coords[i], coords[j], strict=True))
        interval = t * t - x * x - y * y
        assert interval != 0
        assert (labels[i] in order[labels[j]]) == (interval > 0 and t > 0)
        assert (labels[j] in order[labels[i]]) == (interval > 0 and t < 0)
        interior += interval > 0
    witness = chart["flat_one_space_one_time_obstruction"]
    indices = witness["antichain"]
    assert all(
        labels[i] not in order[labels[j]] and labels[j] not in order[labels[i]]
        for i, j in combinations(indices, 2)
    )
    pairs = []
    for row in witness["two_predecessor_intersections"]:
        later = labels[row["later_event"]]
        actual = [i for i in indices if labels[i] in order[later]]
        assert actual == row["predecessors_on_antichain"] and len(actual) == 2
        pairs.append(frozenset(actual))
    assert len(set(pairs)) == 3 and len(set.intersection(*(set(x) for x in pairs))) == 1
    # On both a line and a circle, the past of one event cuts an antichain
    # in an interval. A pair isolated by a cone must be consecutive.
    counts = []
    for perm in permutations(indices):
        cyclic = {frozenset((u, v)) for u, v in zip(perm, perm[1:] + perm[:1])}
        counts.append(sum(pair in cyclic for pair in pairs))
    assert max(counts) == 2
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        shared_events=len(labels),
        distinct_pairs=len(labels) * (len(labels) - 1) // 2,
        timelike=interior,
        spacelike=len(labels) * (len(labels) - 1) // 2 - interior,
        antichain=[labels[i] for i in indices],
        demanded_neighbour_pairs=[[labels[i] for i in sorted(pair)] for pair in pairs],
        linear_permutations_checked=len(counts),
        required_pairs=3,
        maximum_realised_even_with_wraparound=max(counts),
    )


def run(sample):
    assert sample["manifests_sha256"] == native.st.MANIFESTS
    graph, parents = native.history(sample)
    tips = [(who, 8) for who in (native.CENTRAL, *graph[native.CENTRAL].values())]
    by_policy = {}
    for policy in ("credited", "all_consultations"):
        views = [native.past(t, policy, parents) for t in tips]
        links, order = native.merged(views)
        by_policy[policy] = (views, links, order)

    # Independently match every credited edge on this domain to the archived order.
    raw = gzip.decompress(native.ORDER.read_bytes())
    recorded = json.loads(raw)
    labels = list(map(tuple, recorded["events_owner_offset_and_version"]))
    reference = {e: set() for e in labels}
    for p, e in recorded["covers_earlier_later_indices"]:
        reference[labels[e]].add(labels[p])

    views, direct, order = by_policy["credited"]
    assert all(prev == reference[e] for e, prev in direct.items())
    assert len(direct) == 379 and len(set.intersection(*(set(v) for v in views))) == 185
    distances = graph_distances(direct)
    report = comparison(direct, views, order, distances)
    local = [comparison(v, [v], order, distances) for v in views]
    shared = set.intersection(*(set(v) for v in views))
    intersection = comparison(shared, [shared], order, distances)
    for check in [report, *local, intersection]:
        assert not (
            check["causal_comparisons_added"] or check["causal_comparisons_lost"]
        )

    other_views, other_direct, other_order = by_policy["all_consultations"]
    assert direct.keys() <= other_direct.keys()
    other_distances = graph_distances(other_direct)
    other_fit = comparison(other_direct, other_views, other_order, other_distances)
    assert not (
        other_fit["causal_comparisons_added"] or other_fit["causal_comparisons_lost"]
    )
    control = comparison(direct, views, order, other_distances)
    assert (
        control["causal_comparisons_added"] and not control["causal_comparisons_lost"]
    )
    witness = [(native.B, 2), (native.A, 5)]
    assert witness in control["causal_comparisons_added"]
    directed_edges = sum(map(len, direct.values()))
    assert report["pairs"] == 71631 and report["timelike"] == 10131
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        material_sample_sha256=sha256(native.SAMPLE.read_bytes()).hexdigest(),
        credited_archive_uncompressed_sha256=sha256(raw).hexdigest(),
        observer_tips=tips,
        chamber_dimensions_spatial=[2, 3],
        native_direct_edges=directed_edges,
        connected_graph_cycle_rank=directed_edges - len(direct) + 1,
        rank_span=[min(v for _, v in direct), max(v for _, v in direct)],
        common_chart=dict(
            time_per_rank="9/8",
            cylinder_length=1,
            maximum_core_to_port="1/32",
            distance_factor_bounds=["1", "17/16"],
        ),
        included_dimension_obstruction=dimension_test(shared, order),
        full_credited_union=report,
        local_restrictions=local,
        common_intersection=intersection,
        all_consultations_own_order=other_fit,
        all_consultations_geometry_on_same_credited_events=control,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    sample = json.loads(native.SAMPLE.read_bytes())
    if args.archive:
        # Native material sampling uses tuples for service slots before serialization.
        # Normalise that representation before comparison with deposited JSON.
        if json.loads(json.dumps(native.aperture(args.archive))) != sample:
            raise SystemExit("Mounted material differs from the deposited aperture")
    data = json.dumps(run(sample), indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(data)
    elif data != RECEIPT.read_text():
        raise SystemExit("Native distances, causal comparisons or controls changed")
    print(
        "Verified smooth distance bounds on all 71,631 pairs, four local pasts and the alternate-reading control."
    )
