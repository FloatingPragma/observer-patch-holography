"""Acquire reciprocal held-stock detector words under the joint source, then audit angular coverage.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from contextlib import nullcontext
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "row_26"
RER = HERE.parents[4]
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, TABLE_HASH, build_table,
)

SOURCE_SEAMS = ((0, 16), (1, 25))
SOURCE = {i for pair in SOURCE_SEAMS for i in pair}
DEPOSIT = HERE / "material-ray-readings.npz"
SUMMARY = HERE / "material-rays.json"


def receipt(rows, graph, reverse, owners):
    """Corroborate launch, arrival and chart-corrected return with the receiving observer."""
    slot = rows[owners, 23]
    peers = graph[owners, slot]
    copies = rows[peers, 37 + reverse[owners, slot]]
    enc = 8 | rows[owners, 31] * 2 | rows[owners, 32]
    if np.any(rows[owners, 2] != 1) or np.any(rows[owners, 22] != 1) or not np.array_equal(enc, copies):
        raise ValueError("A single-stock detector lacks a reciprocal terminal copy")
    return copies


def instruments(joint):
    rows, graph = joint["rows"], joint["graph"]
    owners = np.flatnonzero(np.all((rows[:, :, 0] == 1) & (rows[:, :, 2] == 1) & (rows[:, :, 22] == 1), axis=0))
    peers = graph[owners, rows[0, owners, 23]]
    if set(owners) & SOURCE or set(peers) & SOURCE:
        raise ValueError("Joint-source preparations and material probes overlap")
    return owners, peers


def acquire(joint, exterior, table):
    owners, peers = instruments(joint)
    n_trials, n_blades = 157, 24
    words = np.empty((4, n_trials, n_blades, len(owners)), dtype=np.uint8)
    with TemporaryDirectory() as tmp:
        scratch = Path(tmp)
        kernel = NativePreparation(scratch, table or build_table(scratch),
                                   int(exterior["level"]), int(exterior["seed"]), release="20261201-coupled-v2")
        if not np.array_equal(kernel.graph, joint["graph"]) or not np.array_equal(kernel.untreated, exterior["primary_rows"]):
            raise ValueError("Native graph or untreated run disagrees with the registered release")
        for arm, reference in enumerate(joint["rows"]):
            source_settings = {i: (int(reference[i, 0]), -1, -1, -1) for i in SOURCE}
            if not np.array_equal(kernel.run(source_settings), reference):
                raise ValueError("Sharp preparation has changed")
            settings = dict(source_settings)
            for trial, blade in np.ndindex(n_trials, n_blades):
                for owner in owners:
                    settings[owner] = (-1, trial, blade, -1)
                rows = kernel.run(settings)
                # Probe setting acts after all primary writes and booking. Compare all 80
                # primary outcomes, reciprocal seam words and accepted physical frames.
                if (not np.array_equal(rows[:, :29], reference[:, :29])
                        or not np.all(rows[owners, 29] == trial) or not np.all(rows[owners, 30] == blade)):
                    raise ValueError("A terminal intervention changed its source or geometry, or did not run")
                words[arm, trial, blade] = receipt(rows, kernel.graph, kernel.reverse, owners)
    return dict(words=words, owners=owners, peers=peers)


def switch_census(exterior):
    graph, reverse = exterior["neighbors"], exterior["reverse"]
    h = exterior["first_receipts"]
    analyses = []
    for design, arms in enumerate(exterior["rows"]):
        counts = Counter()
        for center, (low, high) in enumerate(arms):
            changed = {center} if design == 0 else {center, int(np.argmax(h[:, center] >> 4))}
            senders = np.array([i for i in range(len(graph)) if i not in changed
                                and low[i, 0] == high[i, 0] == 1], dtype=int)
            accepted = (low[senders, 22] == 1, high[senders, 22] == 1)
            counts["eligible_initial_single_senders"] += len(senders)
            counts["accepted_only_in_one_arm"] += int(np.sum(accepted[0] != accepted[1]))
            for arm, mask in zip((low, high), accepted, strict=True):
                receipt(arm, graph, reverse, senders[mask])
            matched = senders[accepted[0] & accepted[1]]
            delta = receipt(low, graph, reverse, matched) != receipt(high, graph, reverse, matched)
            physical_change = np.any(low[matched, 23:31] != high[matched, 23:31], axis=1)
            counts["matched_transmissions"] += len(matched)
            counts["changed_source_or_receiver_mouth_chart_or_comparison_setting"] += int(np.sum(physical_change))
            counts["changed_corroborated_detector_word"] += int(np.sum(delta))
            for owner, changed_word in zip(matched, delta, strict=True):
                destination = int(graph[owner, low[owner, 23]])
                if destination in changed:
                    counts["arrived_at_a_switched_site"] += 1
                    counts["changed_word_at_switched_site"] += int(changed_word)
                elif any(i in changed for i in (*graph[owner], *graph[destination])):
                    counts["independent_ray_adjacent_to_a_switched_site"] += 1
                    counts["changed_word_next_to_switched_site"] += int(changed_word)
        analyses.append(dict(counts))
    return dict(single_source=analyses[0], fixed_total_relocation=analyses[1])


def summarize(deposit, joint, exterior):
    owners, peers = instruments(joint)
    if not np.array_equal(deposit["owners"], owners) or not np.array_equal(deposit["peers"], peers):
        raise ValueError("Detector roster disagrees with registered preparations")
    words = deposit["words"]
    if words.shape != (4, 157, 24, len(owners)) or np.any((words < 8) | (words > 11)):
        raise ValueError("Incomplete material detector scan")
    changed = np.any(words != words[:1], axis=0)
    hits = words[0]
    # Same owner, analyzer and random detector draw, varied action. Select no blades using outcome.
    order = [(i, j) for i in range(12) for j in range(12) if i != j]
    reverse_pairs = [(25 + order.index((i, j)), 25 + order.index((j, i))) for i in range(12) for j in range(i+1, 12)]
    order_changes = [hits[a] != hits[b] for a, b in reverse_pairs]
    sign_changes = hits[1:25:2] != hits[2:25:2]
    nearest = joint["receipts"][0] >> 4
    source_words = (joint["receipts"][:, 13, :] >> 2) & 3
    bits = []
    for arm in source_words:
        word = []
        for a, b in SOURCE_SEAMS:
            if sorted([int(arm[a]), int(arm[b])]) != [0, 2]:
                raise ValueError("Reader 13 lacks a complementary source pair")
            word.append(int(arm[a]) // 2)
        bits.append(word)
    if bits != [[0, 0], [0, 1], [1, 0], [1, 1]]:
        raise ValueError("Reader 13 failed to distinguish all four source preparations")
    fair, paired = np.array([4, 4, 4, 4])/16, np.array([6, 2, 2, 6])/16
    joint_entropy_change = fair @ np.log(fair) - paired @ np.log(paired)
    return {
        "law": "Reciprocal Seam v3", "level": int(exterior["level"]), "seed": int(exterior["seed"]),
        "applied_source_seams": [list(s) for s in SOURCE_SEAMS], "registered_entropy_reader": 13,
        "observer_13_source_words": bits, "paired_minus_fair_joint_entropy_nats": float(joint_entropy_change),
        "material_kernel_table_sha256": TABLE_HASH,
        "inputs_sha256": {name: sha256((PREVIOUS / name).read_bytes()).hexdigest() for name in
                          ("boundary-survey-records.npz", "exterior-source-observations.npz")},
        "corroborated_readings_sha256": sha256(words.tobytes()).hexdigest(),
        "physical_rays": [[int(i), int(j)] for i, j in zip(owners, peers, strict=True)],
        "new_native_sphere_acquisitions": 4 * 157 * 24, "settings_per_ray_per_arm": 157 * 24,
        "four_arm_ray_settings": int(changed.size), "four_arm_ray_settings_with_a_changed_word": int(changed.sum()),
        "minimum_receipt_distance_to_prepared_seams": int(nearest[np.ix_(np.r_[owners, peers], sorted(SOURCE))].min()),
        "minimum_receipt_distance_to_independent_formation_witness_66": int(nearest[np.r_[owners, peers], 66].min()),
        "staging_control_differences_from_idle": int(np.sum(hits[1:] != hits[:1])),
        "signed_pulse_controls": {"pairs": int(sign_changes.size), "changed": int(sign_changes.sum())},
        "order_reversal_controls": {"pairs": int(np.size(order_changes)), "changed": int(np.sum(order_changes))},
        "distinct_incoming_recorded_ray_counts_per_receiver": sorted(Counter(map(int, peers)).values()),
        "single_site_and_relocation_archived_comparison": switch_census(exterior),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="Optional checksum-verified production table")
    parser.add_argument("--audit", action="store_true", help="Recompute comparison using the deposited detector readings")
    parser.add_argument("--verify", action="store_true", help="Reacquire all settings and compare both deposits")
    args = parser.parse_args()
    with np.load(PREVIOUS / "boundary-survey-records.npz", allow_pickle=False) as joint, np.load(
        PREVIOUS / "exterior-source-observations.npz", allow_pickle=False
    ) as exterior:
        source = np.load(DEPOSIT, allow_pickle=False) if args.audit else nullcontext(acquire(joint, exterior, args.tables))
        with source as deposit:
            report = summarize(deposit, joint, exterior)
            if args.verify and not args.audit:
                with np.load(DEPOSIT, allow_pickle=False) as old:
                    if set(old.files) != set(deposit) or any(not np.array_equal(old[k], deposit[k]) for k in deposit):
                        raise SystemExit("Deposited rays differ from reacquisition")
            if args.audit or args.verify:
                if report != json.loads(SUMMARY.read_text()):
                    raise SystemExit("Deposited comparison differs")
            else:
                np.savez_compressed(DEPOSIT, **deposit)
                SUMMARY.write_text(json.dumps(report, indent=2) + "\n")
            print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
