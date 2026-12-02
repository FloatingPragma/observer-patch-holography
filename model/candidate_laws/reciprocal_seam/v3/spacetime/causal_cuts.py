"""Reduce a native read-from order to paired past and future version profiles."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

from ...openwave.row_30.cross_level import require


HERE = Path(__file__).resolve().parent


def station_chains(events, stations):
    chains = [[(v, i) for i, (owner, v) in enumerate(events) if owner == station]
              for station in stations]
    for chain in chains:
        require(chain and [v for v, _ in chain] == list(range(len(chain))),
                "Chains must be complete prefixes")
    return chains


def endpoints(i, chains, past):
    latest = tuple(max((v for v, j in c if (past[i] >> j) & 1), default=None) for c in chains)
    earliest = tuple(min((v for v, j in c if (past[j] >> i) & 1), default=None) for c in chains)
    return latest, earliest


def measure():
    directory = HERE.parent / "observer_tests/causality"
    receipt = json.loads((directory / "observer-past.json").read_text())
    raw = gzip.decompress((directory / "observer-past-order.json.gz").read_bytes())
    digest = sha256(raw).hexdigest()
    require(digest == receipt["order_uncompressed_json_sha256"], "Causal order digest differs")
    order = json.loads(raw)
    views = json.loads((HERE / "native-wave-views.json").read_text())
    receivers = views["receiver_offsets_centre_then_slot_0_1_2"]
    home = receivers[0]
    require(len(set(receivers)) == 4 and home == order["center_offset"] == receipt["center_offset"]
            and views["journal_sha256"] == receipt["archive_sha256"]
            and views["material_sha256"] == receipt["material_sha256"], "Observer or inputs differ")
    events = [tuple(e) for e in order["events_owner_offset_and_version"]]
    parents = [[] for _ in events]
    children = [[] for _ in events]
    for i, j in order["covers_earlier_later_indices"]:
        require(i < j and events[j][1] == events[i][1] + 1, "Invalid supplying edge")
        parents[j].append(i)
        children[i].append(j)
    central_first = events.index((home, 1))
    require({events[i] for i in parents[central_first]} == {(o, 0) for o in receivers},
            "Selected peers must supply the first central comparison")
    past = []
    for i in range(len(events)):
        mask = 1 << i
        for j in parents[i]:
            mask |= past[j]
        past.append(mask)
    tip = events.index((home, order["tip_version"]))
    require(past[tip].bit_count() == len(events), "Order contains an event outside the central past")
    chains = station_chains(events, receivers)
    extra_past = past[events.index((home, 2))] & ~past[central_first]
    extra = sorted(o for i, (o, v) in enumerate(events) if v == 0 and (extra_past >> i) & 1)
    require(len(extra) == 5 and set(extra).isdisjoint(receivers), "Unexpected version-two sources")
    extra_chains = station_chains(events, extra)
    narrow_counts, wide_counts = Counter(), Counter()

    cuts = defaultdict(list)
    central_predictions = 0
    reasons = Counter()
    spans = Counter()
    participating = set()
    for i, (owner, version) in enumerate(events):
        if owner in receivers:
            reasons["events_on_selected_chains"] += 1
            continue
        if version == 0:
            reasons["other_preparations"] += 1
            continue
        latest, earliest = endpoints(i, chains, past)
        if None in latest or None in earliest:
            missing = tuple(name for name, array in (("past", latest), ("future", earliest)) if None in array)
            reasons["missing_" + "_and_".join(missing) + "_endpoint_in_selected_past"] += 1
            continue
        # The signature records three neighbours only. Shared clocks and
        # geometric positions play no role in these version-based bounds.
        sig = (tuple(latest[1:]), tuple(earliest[1:]))
        cuts[sig].append((i, latest[0], earliest[0]))
        central_predictions += (max(latest[1:])-1, min(earliest[1:])+1) == (latest[0], earliest[0])
        spans[earliest[0]-latest[0]] += 1
        participating.add(owner)
        if owner not in extra:
            extra_lo, extra_hi = endpoints(i, extra_chains, past)
            if None not in extra_lo and None not in extra_hi:
                narrow_counts[latest, earliest] += 1
                wide_counts[latest + extra_lo, earliest + extra_hi] += 1

    eligible = sum(map(len, cuts.values()))
    require(eligible and eligible + sum(reasons.values()) == len(events), "Incomplete classification")
    mixed = sum(len({(lo, hi) for _, lo, hi in members}) > 1 for members in cuts.values())
    full_cuts = {(lo, peer_lo, hi, peer_hi) for (peer_lo, peer_hi), members in cuts.items()
                 for _, lo, hi in members}
    example, members = next((sig, xs) for sig, xs in cuts.items() if len(xs) > 1)
    first, second = members[:2]
    require(sum(narrow_counts.values()) == sum(wide_counts.values()) > 0, "Unequal nested cohorts")
    return {
        "schema": "reciprocal-seam-v3.two-sided-version-cuts.v1",
        "source_order_uncompressed_sha256": digest, "source_journal_sha256": receipt["archive_sha256"],
        "selected_central_tip": order["tip_version"], "receiver_offsets_centre_then_slots": receivers,
        "last_available_versions_of_selected_chains": [c[-1][0] for c in chains],
        "causal_order_events": len(events), "mutually_exclusive_exclusions": dict(sorted(reasons.items())),
        "eligible_productive_events": eligible, "eligible_distinct_observers": len(participating),
        "three_peer_two_sided_version_signatures": len(cuts), "four_station_signatures": len(full_cuts),
        "events_sharing_a_three_peer_signature": sum(len(xs) for xs in cuts.values() if len(xs)>1),
        "classes_with_conflicting_central_endpoints": mixed,
        "central_endpoint_pairs_matched_by_extrema_rule": central_predictions,
        "nested_station_comparison": {
            "additional_receiver_offsets": extra,
            "selection": "Preparations ancestral to central version two but not central version one. Both arrays use only non-array productive events for which all nine stations have both endpoints in the accessible past.",
            "common_event_count": sum(wide_counts.values()),
            "distinct_four_station_profiles": len(narrow_counts),
            "distinct_nine_station_profiles": len(wide_counts),
            "events_with_a_nonunique_four_station_profile": sum(n for n in narrow_counts.values() if n > 1),
            "events_with_a_nonunique_nine_station_profile": sum(n for n in wide_counts.values() if n > 1),
        },
        "central_bracket_span_in_versions_and_event_count": sorted(spans.items()),
        "example_aliased_peer_latest_and_earliest": example,
        "aliased_commits": [{
            "owner_offset_and_version": events[i], "central_latest_and_earliest": [lo, hi],
            "immediate_suppliers": [events[j] for j in parents[i]],
            "immediate_receivers_in_central_tip_past": [events[j] for j in children[i]],
        } for i, lo, hi in (first, second)],
        "definitions": "For each event on a station outside the array, use the latest chain element below it and the earliest chain element above it under transitive closure of verified productive dependencies. Omit preparations and menus missing an endpoint. Use max(peer latest)-1 and min(peer earliest)+1 to predict the held central endpoints.",
        "scope": "All events and chains belong to the finite causal past of central version 16. These comparable endpoints are journal ordinals. Missing endpoints express absence in this finite suborder, and distinct native events may share a signature. Physical null propagation, a conformal boundary, local clock rates and metric scale are additional identifications.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = json.dumps(measure(), indent=2) + "\n"
    if args.verify:
        require(out == (HERE / "causal-cuts.json").read_text(), "Two-sided cutoff result differs")
    else:
        print(out, end="")
