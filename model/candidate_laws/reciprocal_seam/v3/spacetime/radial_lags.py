"""Test receiver-relative information depths against later productive comparisons."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...openwave.row_28.clocked_waist_ambiguity import STOP, inventory, relay
from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from ..observer_tests.causality.observer_past import authenticate_suppliers, predecessors


HERE = Path(__file__).resolve().parent


def view(home, row, neighbors):
    depths = inventory(home, neighbors)
    reads, successors, count, _ = relay(home, depths, row, neighbors, lambda a, b: 0)
    events, parents = predecessors((home, STOP), successors, count)
    authenticate_suppliers(events, parents, depths, row, neighbors, reads, home)
    require(max(depths.values()) == STOP, "Need a witnessed origin at the edge of the window")
    index = {e: i for i, e in enumerate(events)}
    past = []
    for e in events:
        bits = 1 << index[e]
        for parent in parents[e]:
            bits |= past[index[parent]]
        past.append(bits)
    require(past[index[home, STOP]].bit_count() == count, "Incomplete receiving history")
    received = {}
    slots = {peer: slot for slot, peer in neighbors(home).items()}
    for version in range(1, STOP + 1):
        tip = (home, version)
        fresh = past[index[tip]] & ~past[index[home, version - 1]]
        suppliers = [(slots[p[0]], past[index[p]]) for p in parents[tip] if p[0] != home]
        while fresh:
            bit = fresh & -fresh
            fresh ^= bit
            e = events[bit.bit_length() - 1]
            if e[0] != home:
                received[e] = (version, sorted(slot for slot, shared in suppliers if shared & bit))
    scores = Counter()
    failures = []
    ages_at_slot = defaultdict(list)
    for owner, (depth, ingress, _) in sorted(reads.items()):
        if owner == home:
            continue
        require(depth == depths[owner] == received[owner, 0][0], "Initial first receipt differs")
        # A witness STOP hops from home is at least STOP-depth hops from owner.
        # Thus the owner's component contains fresh original readings at every
        # distance up to STOP-depth, so all these local productive events exist.
        for v in range(1, STOP - depth + 1):
            predicted = v + depth
            arrival, incoming = received.get((owner, v), (None, []))
            if arrival == predicted:
                scores["correct"] += 1
            elif arrival is None:
                scores["outside_tip_past"] += 1
            else:
                scores["different_first_version"] += 1
                failures.append({"owner": owner, "source_version": v, "predicted": predicted, "observed": arrival})
            if len(incoming) == 1:
                ages_at_slot[arrival, incoming[0]].append((arrival - v, owner, v, ingress))
    sample = ages_at_slot[8, 0]
    require(len({x[0] for x in sample}) > 1, "No mixed-depth example")
    by_age = {}
    for age, owner, version, ingress in sorted(sample):
        by_age.setdefault(str(age), {"source_offset": owner, "source_version": version,
                                     "initial_report_ingress": ingress})
    panel = {"receiver_offset": home, "tip_version": STOP, "initial_remote_origins": len(reads) - 1,
             "authenticated_events_in_tip_past": count, "eligible_later_source_updates": sum(scores.values()),
             "predictions_correct": scores["correct"], "different_first_version": failures,
             "without_receipt_through_tip": scores["outside_tip_past"],
             "version_8_slot_0_lag_and_example": by_age}
    return panel, reads, received


def measure(material):
    directory = RUNS / "level202-r3000"
    manifest = json.loads((directory / "level202-central.json").read_text())
    home = int(manifest["observer_native_address"]) - int(manifest["key_offset_base"])
    literal = central_reads(directory / manifest["journal"], manifest, max_version=STOP)
    lookup = level202_rows(material, manifest)

    def row(owner):
        return lookup(np.uint64(owner))

    neighbors = enrolled_graph(row)
    peer = neighbors(home)[0]
    a, first_reads, first = view(home, row, neighbors)
    b, second_reads, second = view(peer, row, neighbors)
    require(first_reads == literal, "Central sharp reports differ from release")
    registered = json.loads((HERE.parent / "observer_tests/causality/observer-past.json").read_text())
    require([a["authenticated_events_in_tip_past"], b["authenticated_events_in_tip_past"]] ==
            [registered["by_tip"][-1]["tip_past_including_tip"]["events"], registered["neighbor_view"]["second_tip_past_including_tip"]]
            and peer == registered["neighbor_view"]["second_receiver_offset"], "Different audit domains")
    shared = sorted(e for e in first.keys() & second.keys() if e[1] > 0 and e[0] not in (home, peer))
    shift = Counter()
    exact = 0
    examples = {}
    for e in shared:
        owner, v = e
        delta = second[e][0] - first[e][0]
        shift[delta] += 1
        change = second_reads[owner][0] - first_reads[owner][0]
        exact += change == delta
        if delta and len(first[e][1]) == len(second[e][1]) == 1:
            examples.setdefault(str(delta), {"source_offset": owner, "source_version": v,
                                             "first_receiver_version_slot": [first[e][0], *first[e][1]],
                                             "second_receiver_version_slot": [second[e][0], *second[e][1]]})
    return {
        "schema": "reciprocal-seam-v3.observer-relative-information-depth.v1",
        "journal_sha256": manifest["journal_file_sha256"], "material_sha256": registered["material_sha256"],
        "views": [a, b],
        "recentered_shared_updates": {"count": len(shared), "earlier_or_later_version_at_second_receiver": sorted(shift.items()),
                                      "change_predicted_by_difference_of_initial_lags": exact, "examples": examples,
                                      "event_list_sha256": sha256(json.dumps(shared).encode()).hexdigest()},
        "rule": "For each receiver and each named origin, use its initial sharp report's recorded version d as the lag. Predict that each later source snapshot v first contributes to the receiver at v+d. Select tests with v>=1 and v+d<=16 before consulting their outcomes. A missing contribution counts as a failed prediction in this window. For the single-slot examples all productive paths into that first central update use the displayed final peer, regardless of paths earlier in its past.",
        "scope": "Receiver 0's original first receipts and authenticated productive dependencies on the two replayed histories. Source updates need not contain a new-field emission. Version is a local comparison index. Multiple lags at one receiving version and ingress establish coexisting information depths. A shared line of sight, physical range and expansion require separate observables.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.material)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(encoded == (HERE / "radial-lags.json").read_text(), "Radial-lag result changed")
    else:
        print(encoded, end="")
