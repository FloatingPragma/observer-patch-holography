"""Compare the added Level 202 tag returns to observer 0's archived arrivals."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

from ...openwave.row_28.clocked_waist_ambiguity import STOP, closed_paths, transcript_digest
from ...openwave.row_30.cross_level import RUNS, central_reads, require


HERE = Path(__file__).resolve().parent


def measure():
    directory = RUNS / "level202-r3000"
    manifest = json.loads((directory / "level202-central.json").read_text())
    survey_dir = HERE.parents[1] / "openwave/row_28"
    survey = json.loads((survey_dir / "beacon_area/results.json").read_text())
    home = int(manifest["observer_native_address"]) - int(manifest["key_offset_base"])
    require(survey["receiver_offset"] == home and survey["echo_causal_tip"] == STOP
            and STOP < manifest["first_halo_version"], "Receiver or certified window differs")
    require(survey["journal_sha256"] == manifest["journal_file_sha256"]
            and all(manifest["inputs_sha256"][k] == v for k, v in survey["material_sha256"].items()),
            "Survey inputs differ from the registered run")
    archived = central_reads(directory / manifest["journal"], manifest, max_version=STOP)

    # Forward the hypothetical tags on the already reconstructed dependency order.
    # This passive reduction does not update any underlying observer record.
    causal_dir = HERE.parent / "observer_tests/causality"
    causal = json.loads((causal_dir / "observer-past.json").read_text())
    order_bytes = gzip.decompress((causal_dir / "observer-past-order.json.gz").read_bytes())
    require(sha256(order_bytes).hexdigest() == causal["order_uncompressed_json_sha256"]
            and causal["archive_sha256"] == survey["journal_sha256"]
            and causal["material_sha256"] == survey["material_sha256"], "Order inputs differ")
    order = json.loads(order_bytes)
    require(order["center_offset"] == home and order["tip_version"] == STOP, "Wrong causal tip")
    events = [tuple(event) for event in order["events_owner_offset_and_version"]]
    successors = defaultdict(list)
    for earlier, later in order["covers_earlier_later_indices"]:
        successors[events[earlier]].append(events[later])
    direct, pairs = closed_paths(home, successors)
    digest = transcript_digest(archived, direct, pairs)
    require(digest == survey["matched_echo_transcript_sha256"], "Different added tag transcript")
    returns = {owner: version for owner, version in direct if version is not None}
    cohorts = Counter()
    residuals = Counter()
    for owner, version in returns.items():
        arrival, slot, _ = archived[owner]
        require(slot in (0, 1, 2), "Expected an incoming seam receipt")
        cohorts[version, slot] += 1
        residuals[version - 2 * arrival] += 1
    recorded = {owner: shell["return_version"] for shell in survey["all_echo_shells"]
                for owner in shell["responder_offsets"]}
    require(returns == recorded and len(returns) == survey["all_responding_beacon_count"],
            "Replayed responder population differs from the survey")
    return {
        "central_observer_offset": home, "central_tip_version": STOP,
        "journal_sha256": survey["journal_sha256"], "tag_transcript_sha256": digest,
        "causal_order_uncompressed_sha256": causal["order_uncompressed_json_sha256"],
        "original_first_arrivals_through_tip": len(archived),
        "landmarks_with_tag_return": len(returns), "occupied_slot_and_return_version_pairs": len(cohorts),
        "return_version_and_counts_at_ingress_slots_0_1_2": [
            [v, *[cohorts[v, slot] for slot in (0, 1, 2)]] for v in sorted(set(returns.values()))],
        "return_version_minus_twice_first_arrival_version_counts": {
            str(residual): count for residual, count in sorted(residuals.items())},
        "scope": "First arrival and ingress are native sharp-journal records. Return versions are from an added tag service on the same productive dependencies. Each version is an ordinal in the central journal. A first ingress identifies a seam, and a return identifies a service duration.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        require(result == json.loads((HERE / "tag-depth.json").read_text()), "Different tag-depth receipt")
    else:
        print(json.dumps(result, indent=2))
