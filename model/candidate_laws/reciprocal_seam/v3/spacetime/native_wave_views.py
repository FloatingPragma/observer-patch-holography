"""Compare one original sharp report at four Level 202 viewpoints."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from ...openwave.row_28.clocked_waist_ambiguity import STOP, inventory, relay
from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from ..observer_tests.causality.observer_past import checked_preparation


HERE = Path(__file__).resolve().parent


def relative(values):
    first = min(values)
    return tuple(v - first for v in values)


def modal(counts):
    return min(counts, key=lambda value: (-counts[value], value))


def discriminate(records, feature):
    """Bound any deterministic range lookup; separately hold out each named origin."""
    groups = defaultdict(list)
    for record in records:
        groups[feature(record)].append(record)
    total = Counter(rec["versions"][0] for rec in records)
    ceiling = held_correct = fallback = ambiguous = ambiguous_classes = 0
    witness = None
    largest_span = 0
    for key, panel in sorted(groups.items()):
        ordered = sorted(panel, key=lambda r: (r["versions"][0], r["origin"]))
        counts = Counter(r["versions"][0] for r in ordered)
        ceiling += max(counts.values())
        if len(counts) > 1:
            ambiguous_classes += 1
            ambiguous += len(ordered)
        span = ordered[-1]["versions"][0] - ordered[0]["versions"][0]
        if span > largest_span:
            largest_span = span
            witness = {"profile": list(key), "near": ordered[0], "far": ordered[-1]}
        for rec in ordered:
            target = rec["versions"][0]
            train = counts.copy() if len(ordered) > 1 else total.copy()
            fallback += len(ordered) == 1
            train[target] -= 1
            if not train[target]:
                del train[target]
            held_correct += modal(train) == target
    return {
        "distinct_profiles": len(groups), "profiles_spanning_multiple_ranges": ambiguous_classes,
        "origins_with_nonunique_range": ambiguous,
        "maximum_exact_in_sample_predictions_for_any_profile_only_rule": ceiling,
        "leave_one_origin_out_exact_modal_predictions": held_correct,
        "held_origins_without_a_matching_training_profile": fallback,
        "maximum_range_difference_with_identical_profile": largest_span,
        "example_of_maximum_alias": witness,
    }


def timing_curvature(record):
    versions = record["versions"]
    differences = [v - versions[0] for v in versions[1:]]
    require(all(v in (-1, 1) for v in differences), "A peer difference falls outside the two observed levels")
    k = sum(differences)
    require(k == 3 - 2*differences.count(-1), "Sum disagrees with the earliest-peer multiplicity")
    return k


def curvature_audit(reports):
    k = np.array([timing_curvature(r) for r in reports])
    ranges = np.array([r["versions"][0] for r in reports])
    predicted = np.empty(len(reports), dtype=float)
    for value in sorted(set(k)):
        mask = k == value
        group = ranges[mask]
        require(len(group) > 1, "Cannot hold out one source from this curvature class")
        predicted[mask] = (sum(group) - group) / (len(group)-1)
    baseline = (sum(ranges) - ranges) / (len(ranges)-1)
    return {
        "definition": "K is the sum of three peer arrival versions minus three times the central arrival version. Every measured difference is either -1 or +1, so K equals 3-2m when m peers share the earliest arrival. K carries exactly the same information as m on this menu.",
        "range_and_counts_at_K_minus3_minus1_plus1": [
            [int(r), *[int(np.count_nonzero((ranges == r) & (k == v))) for v in (-3, -1, 1)]]
            for r in sorted(set(ranges))],
        "K_and_minimum_maximum_native_range": [
            [int(v), int(ranges[k == v].min()), int(ranges[k == v].max())] for v in sorted(set(k))],
        "spearman_rank_correlation_with_native_range": round(float(spearmanr(k, ranges).statistic), 7),
        "leave_one_origin_out_conditional_mean_range_rmse_hops": round(float(np.mean((predicted-ranges)**2)**.5), 7),
        "leave_one_origin_out_unconditional_mean_range_rmse_hops": round(float(np.mean((baseline-ranges)**2)**.5), 7),
        "scope": "An ordinal contrast of first arrivals at four named stations. A geometrical normal component or physical wavefront Laplacian requires calibrated baselines, chart orientations and a clocked material signal. No signed twelve-port load vector is measured by this contrast.",
    }


def measure(material):
    directory = RUNS / "level202-r3000"
    manifest = json.loads((directory / "level202-central.json").read_text())
    home = int(manifest["observer_native_address"]) - int(manifest["key_offset_base"])
    require(STOP + 1 < manifest["first_halo_version"], "Window meets the first halo")
    archive = central_reads(directory / manifest["journal"], manifest, max_version=STOP)
    lookup = level202_rows(material, manifest)

    def row(owner):
        return lookup(np.uint64(owner))

    neighbors = enrolled_graph(row)
    require(set(neighbors(home)) == {0, 1, 2}, "Expected three enrolled viewpoints")
    receivers = [home, *[neighbors(home)[slot] for slot in range(3)]]
    histories = []
    for receiver in receivers:
        distances = inventory(receiver, neighbors)
        # Forward original sealed loads only. The zero argument bypasses an
        # optional link deadline; the read rule does not depend on flight time.
        reads, _, _, _ = relay(receiver, distances, row, neighbors, lambda i, j: 0)
        require(set(reads) == set(distances), "Incomplete first-receipt inventory")
        for origin, (version, _, value) in reads.items():
            require(version == distances[origin] and value == checked_preparation(origin, row, neighbors),
                    "First receipt differs from enrolled range or measured preparation")
        histories.append(reads)
    require(histories[0] == archive, "Replay differs from the released central first receipts")

    reports = []
    ingress_hits = tied = 0
    arrival_differences = Counter()
    for origin, (version, slot, load) in sorted(archive.items()):
        # Every origin through STOP-1 at the centre is within STOP of all
        # three adjacent receivers. Exclude the four stations' own origins.
        if not 2 <= version < STOP:
            continue
        four = [history[origin] for history in histories]
        require(all(r[2] == load for r in four), "Observers recorded different source loads")
        versions = [r[0] for r in four]
        ports = [r[1] for r in four]
        require(all(s in (0, 1, 2) for s in ports), "Unexpected own preparation")
        peer_versions = versions[1:]
        first = min(peer_versions)
        earliest = [s for s, v in enumerate(peer_versions) if v == first]
        ingress_hits += min(earliest) == slot
        tied += len(earliest) > 1
        require(version == first + 1 and all(abs(v-version) <= 1 for v in peer_versions),
                "Adjacent native versions violate the one-comparison report rule")
        arrival_differences[tuple(v-version for v in peer_versions)] += 1
        reports.append({"origin": origin, "versions": versions, "ingress": ports, "load": load})
    require(reports and ingress_hits == len(reports), "Peer profile did not predict central ingress")
    menus = {
        "no_features": lambda r: (),
        "ordinal_curvature_sum": lambda r: (timing_curvature(r),),
        "three_peer_relative_arrivals": lambda r: relative(r["versions"][1:]),
        "four_relative_arrivals": lambda r: relative(r["versions"]),
        "four_relative_arrivals_four_ingress_slots_and_common_load":
            lambda r: (*relative(r["versions"]), *r["ingress"], r["load"]),
    }
    return {
        "schema": "reciprocal-seam-v3.native-wave-views.v1", "receiver_offsets_centre_then_slot_0_1_2": receivers,
        "receiver_replay_cutoff": STOP, "central_range_interval_inclusive": [2, STOP-1],
        "journal_sha256": manifest["journal_file_sha256"],
        "material_sha256": {name: manifest["inputs_sha256"][name] for name in
                            ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        "archived_central_first_receipts_checked": len(archive), "common_nonlocal_original_reports": len(reports),
        "four_station_readings_sha256": sha256(json.dumps(reports, separators=(",", ":")).encode()).hexdigest(),
        "range_population": dict(sorted(Counter(r["versions"][0] for r in reports).items())),
        "held_central_ingress_predictions_from_lowest_earliest_peer_slot": ingress_hits,
        "reports_with_tied_earliest_peers": tied,
        "peer_arrival_minus_centre_and_origin_count": [
            [*profile, count] for profile, count in sorted(arrival_differences.items())],
        "ordinal_wavefront_curvature": curvature_audit(reports),
        "range_tests": {name: discriminate(reports, fn) for name, fn in menus.items()},
        "prediction_rule": "Join station readings by origin; omit identity and absolute arrival version from the predictor. For each held source use the modal central range of other sources with its profile. For a previously unseen profile use the overall training mode. Resolve ties by lowest range.",
        "scope": "These are arrivals of named original sharp loads in productive journal versions. Central readings are checked against the released archive and peer readings reconstructed from the same reciprocal records. Enrolled hop count is the range target. No added tag, proper clock, sky-bearing calibration or freely propagating material crest enters these comparisons.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(measure(args.material), indent=2) + "\n"
    if args.verify:
        require(result == (HERE / "native-wave-views.json").read_text(), "Wavefront receipt differs")
    else:
        print(result, end="")
