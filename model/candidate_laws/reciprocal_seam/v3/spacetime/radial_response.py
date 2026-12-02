"""Test radial betweenness with added tag tours on one observer's settled order."""

import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import dist
from pathlib import Path

from ...openwave.row_28.waist_test.heldout_geometry import clock_intervals
from ...openwave.row_30.cross_level import RUNS, central_reads, require


HERE = Path(__file__).resolve().parent


def tagged_tour(order):
    """A tag passes each named reflector at its first reachable recorded commit."""
    events = [tuple(event) for event in order["events_owner_offset_and_version"]]
    parents = [[] for _ in events]
    for earlier, later in order["covers_earlier_later_indices"]:
        require(earlier < later and events[earlier][1] + 1 == events[later][1], "Incorrect parent")
        parents[later].append(earlier)
    chains = defaultdict(list)
    ancestry = []
    for i, (station, _) in enumerate(events):
        mask = 1 << i
        for j in parents[i]:
            mask |= ancestry[j]
        ancestry.append(mask)
        chains[station].append(i)
    home = order["center_offset"]
    start = events.index((home, 0))
    tip = events.index((home, order["tip_version"]))
    require(ancestry[tip].bit_count() == len(events), "Events outside reported past")
    for chain in chains.values():
        require([events[i][1] for i in chain] == list(range(len(chain))), "Incomplete local prefix")

    @cache
    def first_at(station, previous):
        return next((i for i in chains[station] if ancestry[i] & (1 << previous)), None)

    def tour(*reflectors):
        previous = start
        for receiver in (*reflectors, home):
            previous = first_at(receiver, previous)
            if previous is None:
                return None
        return events[previous][1]

    return tour, chains


def optical_control():
    home, near, displaced, far = (0, 0), (1, 0), (0, 1), (3, 0)

    def trip(*stops):
        route = [home, *stops, home]
        return sum(dist(a, b) for a, b in zip(route, route[1:]))

    require(trip(far) == trip(near, far) == trip(far, near), "Collinear optical control")
    require(trip(displaced, far) > trip(far), "Off-ray optical control")
    return {"direct_far": trip(far), "near_then_far": trip(near, far),
            "far_then_near": trip(far, near), "off_ray_then_far": round(trip(displaced, far), 7)}


def measure():
    directory = HERE.parent / "observer_tests/causality"
    register = json.loads((directory / "observer-past.json").read_text())
    raw = gzip.decompress((directory / "observer-past-order.json.gz").read_bytes())
    digest = sha256(raw).hexdigest()
    require(digest == register["order_uncompressed_json_sha256"], "Different observer history")
    order = json.loads(raw)
    home, tip = order["center_offset"], order["tip_version"]
    folder = RUNS / "level202-r3000"
    manifest = json.loads((folder / "level202-central.json").read_text())
    instruments = HERE.parents[1] / "openwave/row_28"
    survey = json.loads((instruments / "beacon_area/results.json").read_text())
    clock_run = json.loads((instruments / "waist_test/results.json").read_text())["level202_certified_window"]
    require(register["archive_sha256"] == survey["journal_sha256"] == clock_run["input_digest"]
            == manifest["journal_file_sha256"], "Different central records")
    require(home == survey["receiver_offset"] and tip == survey["echo_causal_tip"]
            and str(survey["receiver_native_address"]) == clock_run["center"], "Different observer or tip")
    hand = clock_intervals(clock_run["added_local_clock_readout"])
    journal = central_reads(folder / manifest["journal"], manifest, max_version=tip)
    tour, chains = tagged_tour(order)
    direct = {s: tour(s) for s in chains if s != home}
    direct = {s: v for s, v in direct.items() if v is not None}
    registered = {s: shell["return_version"] for shell in survey["all_echo_shells"]
                  for s in shell["responder_offsets"]}
    require(direct == registered, "Direct tag observations disagree")
    for trial in survey["nearest_shell_three_leg_returns"]:
        a, b = trial["reflectors"]
        require((tour(a,b), tour(b,a)) == (trial["forward"], trial["reverse"]), "Tour replay differs")

    counts = Counter()
    successors = defaultdict(set)
    same_depth = defaultdict(set)
    for a in sorted(direct):
        for b in sorted(direct):
            if direct[a] >= direct[b] or journal[a][1:] != journal[b][1:]:
                continue
            counts["eligible_unequal_ranges_same_ingress_and_load"] += 1
            outward = tour(a, b)
            if outward is None:
                counts["forward_censored"] += 1
            elif outward == direct[b]:
                counts["forward_zero_detour"] += 1
                if tour(b, a) == direct[b]:
                    counts["withheld_reverse_matches"] += 1
                    successors[a].add(b)
                    same_depth[b, direct[a]].add(a)
            else:
                counts["forward_positive_detour"] += 1

    chain_count = outer_match = ordered_match = 0
    for a, seconds in list(successors.items()):
        for b in seconds:
            for c in successors.get(b, ()):
                chain_count += 1
                outer_match += tour(a,c) == tour(c,a) == direct[c]
                ordered_match += tour(a,b,c) == tour(c,b,a) == direct[c]

    branching_count = separation_resolved = 0
    example = None
    for (far, near_version), near_sites in sorted(same_depth.items(), key=lambda item:
            (direct[item[0][0]], item[0][1], item[0][0])):
        for a, b in combinations(sorted(near_sites), 2):
            branching_count += 1
            forward, reverse = tour(a,b), tour(b,a)
            if forward is None or reverse is None:
                continue
            if min(hand[forward][0], hand[reverse][0]) > hand[near_version][2]:
                separation_resolved += 1
                if example is None:
                    example = {
                        "near1_near2_far_offsets": [a, b, far],
                        "first_arrival_version_ingress_load": [journal[s] for s in (a,b,far)],
                        "direct_return_versions": [direct[s] for s in (a,b,far)],
                        "near1_far_and_reverse_versions": [tour(a,far), tour(far,a)],
                        "near2_far_and_reverse_versions": [tour(b,far), tour(far,b)],
                        "near1_near2_and_reverse_versions": [forward, reverse],
                        "direct_near_and_near_pair_99pct_clock_intervals": [
                            [round(x,6) for x in hand[v]] for v in (near_version, forward, reverse)],
                    }
    return {
        "schema": "reciprocal-seam-v3.radial-tag-betweenness.v1", "observer_offset": home,
        "journal_sha256": register["archive_sha256"], "causal_order_sha256": digest,
        "central_tip": tip, "recorded_origins": len(journal), "responders_by_tip": len(direct),
        "pair_trials": dict(counts), "three_landmark_chains_selected_by_adjacent_pairs": chain_count,
        "chains_predicting_both_held_outer_pair_tours": outer_match,
        "chains_predicting_both_held_three_landmark_tours": ordered_match,
        "equal_near_return_pairs_with_common_far_landmark": branching_count,
        "held_near_pair_separations_resolved_on_joint_clock_bands": separation_resolved,
        "branching_example": example, "prompt_unit_speed_optical_control": optical_control(),
        "scope": "Native origin, ingress and load matched from the central journal. The named tours are added conditional transponder readings forwarded along productive dependencies. The central clock is the added per-commit hand. Equalities predict return versions in that instrument. Related trials can share paths and timestamps. In a static prompt ruler with a unique minimizing ray to the far source, a zero detour places the near source along that ray. Two such near stations at equal range would coincide and their tour would have the same duration as either direct near return. The witnessed longer tour rejects a unique-ray reading of all these records under those assumptions. Physical source bearings, propagation delays and proper distances remain uncalibrated."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "radial-response.json").read_text(), "Different radial tour receipt")
    else:
        print(output, end="")
