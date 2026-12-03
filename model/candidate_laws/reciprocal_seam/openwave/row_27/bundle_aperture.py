"""Check three-station apertures using the actual material bookings and certified tag itineraries."""
import argparse
from collections import Counter
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.reciprocal_seam.openwave.row_26.regional_ranging import tag_instrument

OUTPUT = HERE / "bundle-aperture.json"


def ranges(closed, stations, starts):
    """Keep ranges only with two positive returns of equal duration in the station journals."""
    sides = {}
    for i, j in combinations(stations, 2):
        forward = closed((j,), center=i, launch=starts[i])
        reverse = closed((i,), center=j, launch=starts[j])
        if forward is not None and forward == reverse and forward > 0:
            sides[i, j] = forward / 2
    return sides


def triangle(triple, sides):
    keys = list(combinations(triple, 2))
    if any(p not in sides for p in keys):
        return None
    lengths = [sides[p] for p in keys]
    if 2 * max(lengths) >= sum(lengths):
        return None
    half = sum(lengths) / 2
    return lengths, sqrt(half * np.prod([half - a for a in lengths]))


def source_mouth(graph, receipts, receiver, emitter):
    """Backtrack genuine supplier receipts to the first gateway on the path from the emitter."""
    n = receiver
    while n != emitter:
        value = int(receipts[n, emitter])
        p = int(graph[n, value & 3])
        if (int(receipts[p, emitter]) >> 4) + 1 != (value >> 4):
            raise ValueError("A source path is missing its previous registered event")
        if p == emitter:
            return int(np.flatnonzero(graph[emitter] == n)[0])
        n = p
    raise ValueError("A path must leave the emitter")


def angular_census(deposit, arms):
    owners = list(map(int, deposit["owners"]))
    receivers = list(map(int, deposit["peers"]))
    graph, receipts = arms["graph"], arms["receipts"]
    masked = receipts & 0xfff3
    if not np.all(masked[0] == masked):
        raise ValueError("Source perturbation changes unmarked tag paths")
    closed, _ = tag_instrument(graph, receipts[0])
    clocked = set(np.flatnonzero(np.all(arms["rows"][:, :, 22] == 1, axis=0)).tolist())
    # Do not impose proximity or equal longitudinal distance when testing whether a material
    # triangle has any chance of being ranged. Initial optical surveys can be performed
    # by neighboring receivers even when no native material beam is aimed at all three.
    by_receiver = dict(zip(receivers, owners, strict=True))
    base = ranges(closed, sorted(receivers), dict.fromkeys(receivers, 0))
    launch_base = ranges(closed, sorted(owners), dict.fromkeys(owners, 0))
    counts = Counter()
    paired = []
    for triple in combinations(sorted(receivers), 3):
        counts["distinct_receiver_triples"] += 1
        recv = triangle(triple, base)
        emit = triangle(tuple(sorted(by_receiver[p] for p in triple)), launch_base)
        if recv:
            counts["nondegenerate_reciprocal_receiver_triangles"] += 1
        if recv and emit:
            counts["matched_emitter_and_receiver_triangles"] += 1
            paired.append({"receivers": list(triple), "receiver_half_return_durations": recv[0],
                        "receiver_Heron_area_in_squared_versions": recv[1],
                        "emitters": [by_receiver[k] for k in triple],
                        "sender_half_return_durations_in_sorted_pair_order": emit[0],
                        "sender_Heron_area_in_squared_versions": emit[1],
                        "receiver_to_sender_optical_area_ratio": recv[1] / emit[1]})
    # The native journal *can* fan out the same named reading. Test every receiver triple
    # for the entropy reader's own tag, with lateral ranging launched when the tag arrives.
    source = 13
    outside = sorted(i for i in range(len(graph)) if i != source)
    starts = {i: int(receipts[0, i, source]) >> 4 for i in outside}
    if any(receipts[0, i, source] == 65535 for i in outside):
        raise ValueError("Incomplete emitter horizon")
    sides = ranges(closed, outside, starts)
    mouths = {i: source_mouth(graph, receipts[0], i, source) for i in outside}
    tag_counts = Counter()
    witnesses = {}
    for triple in combinations(outside, 3):
        tag_counts["candidate_receiver_triples"] += 1
        result = triangle(triple, sides)
        if not result:
            continue
        tag_counts["nondegenerate_reciprocal_triangles_at_reception"] += 1
        same_shell = len({starts[k] for k in triple}) == 1
        three_ports = len({mouths[k] for k in triple}) == 3
        all_hands = all(k in clocked for k in triple)
        if same_shell:
            tag_counts["same_arrival_version_triangles"] += 1
        if same_shell and three_ports:
            tag_counts["same_arrival_version_and_three_launch_gateways"] += 1
        if all_hands:
            tag_counts["all_vertices_have_local_terminal_hands"] += 1
        if same_shell and three_ports and all_hands:
            tag_counts["same_arrival_version_three_launch_gateways_and_three_staged_hands"] += 1
        label = "same_shell_three_ports" if same_shell and three_ports else "any"
        if label not in witnesses:
            witnesses[label] = {"receivers": list(triple), "arrival_versions": [starts[i] for i in triple],
                                "source_gateway_slots": [mouths[i] for i in triple],
                                "reciprocal_half_return_durations": result[0],
                                "Heron_area_in_squared_versions": result[1]}
    return {"law": "Reciprocal Seam v3", "observers": len(graph), "registered_source_arms": 4,
            "material": {"matched_independent_rays": len(owners), "distinct_senders": len(set(owners)),
                         "distinct_receivers": len(set(receivers)),
                         "receivers_with_own_booked_terminal_hand": sorted(set(receivers) & clocked),
                         "reciprocally_ranged_sender_pairs_at_version_zero": len(launch_base),
                         "reciprocally_ranged_receiver_pairs_at_version_zero": len(base),
                         **{k: counts[k] for k in ("distinct_receiver_triples", "nondegenerate_reciprocal_receiver_triangles",
                                                     "matched_emitter_and_receiver_triangles")}, "matched_triangle_records": paired},
            "named_tag": {"emitter": source, "all_four_source_arms_identical_relay_events_and_ingresses": True,
                          "lateral_pairs_with_reciprocal_equal_returns_at_recorded_arrivals": len(sides),
                          **{k: tag_counts[k] for k in ("candidate_receiver_triples", "nondegenerate_reciprocal_triangles_at_reception",
                               "same_arrival_version_triangles", "same_arrival_version_and_three_launch_gateways",
                               "all_vertices_have_local_terminal_hands", "same_arrival_version_three_launch_gateways_and_three_staged_hands")},
                          "examples": witnesses}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with np.load(HERE / "material-ray-readings.npz", allow_pickle=False) as detector, np.load(
        HERE.parent / "row_26" / "boundary-survey-records.npz", allow_pickle=False
    ) as source:
        report = angular_census(detector, source)
    if args.verify:
        if report != json.loads(OUTPUT.read_text()):
            raise SystemExit("Station aperture census differs")
    else:
        OUTPUT.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
