"""Can a traveling native sharp fact also carry a source's terminal pulse?

Replay every supported four-input preparation at one source, holding the
preparations and random draws of the remaining 79 observers fixed.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ...experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ...particles.source_intervention import journals
from ...runs.replay import verify_archive
from ...spacetime.radial_acquisition import selected_route


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
RECEIPT = HERE / "crossed-release.json"


def recorded_fact(history, receiver, source):
    word = int(history[receiver, source])
    if word == 65535:
        raise ValueError("The observer did not receive the selected source fact")
    return {"value": (word >> 2) & 3, "arrival_version": word >> 4, "ingress_slot": word & 3}


def sensitivity_controls(native, table, original, exe, work, source, near, far):
    # Source 5's archived draw misses this contrast. Repeat only its corrected
    # detector sampling, as in radial_acquisition, with identical draws in both arms.
    probs = np.frombuffer(table.read_bytes(), dtype="<f8", count=PROBABILITIES,
                          offset=NUMERIC_OFFSET).reshape(120, 157, 24, 2)
    blade, active = 2, 13
    arms = [native.run({source: (1, trial, blade, 0)}) for trial in (0, active)]
    for arm in arms:
        history, _ = journals(native, arm, exe, work)
        if not np.array_equal(history, original):
            raise ValueError("Source-5 sensitivity control changed a native journal")
    slot = int(native.reverse[source, arms[0][source, 23]])
    archived_bits = [int(a[near, 37 + slot] & 1) for a in arms]
    probabilities = probs[int(arms[0][source, 24]), [0, active], blade, 1]
    if probabilities[0] >= probabilities[1] or not np.array_equal(arms[0][far], arms[1][far]):
        raise ValueError("Invalid held-stock population comparison")
    n = 65536
    seed = 2026120217
    draws = np.random.default_rng(seed).integers(0, 1 << 53, size=n)
    counts = [int((draws < np.ceil(p * (1 << 53))).sum()) for p in probabilities]
    contrast = (counts[1] - counts[0]) / n
    error = sqrt(log(200) / (2 * n))
    if contrast <= error or abs(contrast - np.diff(probabilities)[0]) > error:
        raise ValueError("Repeated booked detector failed its resolved positive control")
    population = {"source": source, "near_receiver": near, "far_receiver": far,
                  "settings": {"load": 1, "trials": [0, active], "analyzer": blade, "collar_sign": 0},
                  "archived_corrected_bits": archived_bits, "matched_draws": n, "sampling_seed": seed,
                  "parked_active_corrected_counts": counts, "paired_contrast": contrast,
                  "paired_99pct_hoeffding_half_width": error,
                  "scope": "Repeated samples of the native corrected booked-copy probability with fresh common detector draws. Their readout changes only the source and its booked receiving slot."}

    # A separately selected sensitivity witness: among held granted sources
    # in ascending address order, 34 is the first with an archived corrected
    # bit changed by trial 1. Analyzer 3 is its first changing analyzer.
    source2, analyzer2 = 34, 3
    two_arms = [native.run({source2: (1, trial, analyzer2, 0)}) for trial in (0, 1)]
    near2 = int(native.graph[source2, two_arms[0][source2, 23]])
    reverse2 = int(native.reverse[source2, two_arms[0][source2, 23]])
    copies = [int(a[near2, 37 + reverse2]) for a in two_arms]
    histories = [journals(native, a, exe, work)[0] for a in two_arms]
    if (not all(np.array_equal(original, h) for h in histories) or not (copies[0] ^ copies[1]) & 1
            or far == near2 or not np.array_equal(two_arms[0][far], two_arms[1][far])):
        raise ValueError("Independent native archived-draw sensitivity witness failed")
    second = {"selection": "Held source selected for a changed corrected bit on the original draws. Observer 64 retained as the far control.",
              "source": source2, "near_receiver": near2, "far_receiver": far,
              "settings": {"load": 1, "trials": [0, 1], "analyzer": analyzer2, "collar_sign": 0},
              "near_parked_active_copy_bytes": copies,
              "observers_with_changed_primary_rows": np.flatnonzero(
                  np.any(two_arms[0] != two_arms[1], axis=1)).tolist(),
              "whole_far_primary_row_identical": True, "all_journals_identical": True,
              "sharp_arrivals_near_far": [recorded_fact(original, r, source2) for r in (near2, far)]}
    return {"original_source_population": population, "independent_archived_sensitivity_witness": second}


def measure(work, table):
    archive_path = archived_run_path("level1-seed2026120113.npz")
    identity = verify_archive(archive_path)
    if not identity["adjacent_manifest_matched"]:
        raise ValueError("Level 1 archive is unregistered")
    with np.load(archive_path, allow_pickle=False) as archive:
        native = NativePreparation(work, table, level=1, seed=int(archive["seed"]), release="20261201-coupled-v2")
        if not np.array_equal(native.untreated, archive["primary_rows"]):
            raise ValueError("Native material differs from the released sphere")
        archived = archive["first_receipts"]
        route = selected_route(native.graph, native.untreated, archived)
    near, source, far = route[0], route[1], route[-1]
    back = int(native.reverse[source, native.untreated[source, 23]])
    exe = work / "scheduled"
    subprocess.run(["c++", "-O3", "-std=c++17", RUNS / "scheduled.cpp", "-o", exe], check=True)
    original, _ = journals(native, native.untreated, exe, work)
    if not np.array_equal(original, archived):
        raise ValueError("Scheduled kernel did not reproduce the released journals")

    load_panels = []
    far_records = set()
    for load in range(3):
        baseline = native.run({source: (load, 0, 0, 0)})
        history, commits = journals(native, baseline, exe, work)
        # Check all versions, ingress and values. Only the chosen origin's value may change.
        predicted = archived.copy()
        seen = predicted[:, source] != 65535
        predicted[seen, source] = (predicted[seen, source] & 0xfff3) | (load << 2)
        if not np.array_equal(history, predicted):
            raise ValueError("Reacquisition changed a route, version, or other origin value")
        parked = {(blade, sign): native.run({source: (load, 0, blade, sign)})
                  for blade in range(24) for sign in range(2)}
        far_journal = history[far].tobytes()
        source_booked = int(baseline[source, 22]) == 1
        changed_near = changed_far = corrected_hits = 0
        changed_owners = set()
        far_parked_counts, far_active_counts = Counter(), Counter()
        first_witness = None
        for trial in range(157):
            for blade in range(24):
                for sign in range(2):
                    rows = parked[blade, sign] if trial == 0 else native.run({source: (load, trial, blade, sign)})
                    idle = parked[blade, sign]
                    # native_inputs reads material columns 0 and 4–13 on a fixed
                    # graph. Equality of 0–13 proves that the seal replay above is
                    # valid for every terminal setting, including parked controls.
                    if not np.array_equal(rows[:, :14], baseline[:, :14]):
                        raise ValueError("Terminal operation changed an input to the journal kernel")
                    far_records.add((rows[far].tobytes(), far_journal))
                    if trial:
                        # Every nonparked realization contributes one observation in
                        # each arm. The observer may use any function of its two records.
                        far_parked_counts[idle[far].tobytes()] += 1
                        far_active_counts[rows[far].tobytes()] += 1
                    changed = np.flatnonzero(np.any(rows != idle, axis=1))
                    changed_owners.update(map(int, changed))
                    changed_near += int(near in changed)
                    changed_far += int(far in changed)
                    idle_copy, active_copy = (int(a[near, 37 + back]) for a in (idle, rows))
                    if source_booked and ((idle_copy ^ active_copy) & 1):
                        corrected_hits += 1
                        if first_witness is None:
                            first_witness = {"trial": trial, "analyzer": blade, "collar_sign": sign,
                                             "parked_copy": idle_copy, "active_copy": active_copy}
        load_panels.append({
            "sharp_preparation": load,
            "source_stock_code": int(baseline[source, 2]),
            "source_terminal_status": int(baseline[source, 22]),
            "executed_nonparked_preparations": 156 * 24 * 2 if source_booked else 0,
            "near_sharp_fact": recorded_fact(history, near, source),
            "far_sharp_fact": recorded_fact(history, far, source),
            "receivers_of_source_fact": int(seen.sum()),
            "journal_sha256": sha256(history.tobytes()).hexdigest(),
            "productive_journal_updates": commits,
            "owners_with_material_changes_versus_matched_parked": sorted(changed_owners),
            "near_material_changes_versus_matched_parked": changed_near,
            "near_corrected_copy_changes_versus_matched_parked": corrected_hits,
            "far_material_changes_versus_matched_parked": changed_far,
            "best_far_parked_vs_active_accuracy_equal_priors": (
                sum(max(far_parked_counts[r], far_active_counts[r])
                    for r in far_parked_counts.keys() | far_active_counts.keys()) / (2 * 156 * 24 * 2)
                if source_booked else None),
            "first_near_corrected_copy_change": first_witness,
        })
    panel = {
        "scope": "Fixed native Level 1 sphere, original common random draws and all four supported source inputs. The compared outputs are the receiver's entire 48-byte primary record and its complete origin journal.",
        "archive_sha256": identity["archive_sha256"], "table_sha256": TABLE_HASH,
        "source": source, "near_receiver": near, "far_receiver": far,
        "registered_route_near_to_far": route,
        "settings": 3 * 157 * 24 * 2, "nonparked_comparisons": 3 * 156 * 24 * 2,
        "load_panels": load_panels,
        "distinct_complete_far_material_rows": len({r for r, _ in far_records}),
        "distinct_complete_far_journals": len({h for _, h in far_records}),
        "distinct_joint_far_readouts": len(far_records),
        "positive_controls": sensitivity_controls(native, table, original, exe, work, source, near, far),
        "timestamp_fields": {
            "sharp_fact": "The receiving observer records a first-arrival version and ingress.",
            "booked_copy": "The receiving peer's booked-copy byte contains the stock class and two detector bits. It has no emission ID or reception clock phase. Source clock exposures refer to its own booked comparison.",
        },
        "far_terminal_arrival_version": None, "candidate_speed_over_c": None,
    }
    return panel


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="Optional deposited native table")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="v3-crossed-release-") as temp:
        work = Path(temp)
        result = measure(work, args.tables or build_table(work))
    if args.verify:
        if result != json.loads(RECEIPT.read_text()):
            raise ValueError("Crossed release differs from the deposited receipt")
    else:
        print(json.dumps(result, indent=2))
