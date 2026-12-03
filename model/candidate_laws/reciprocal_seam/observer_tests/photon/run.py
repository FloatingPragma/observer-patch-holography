"""Test an active receiver's own material detector separately from its journal front.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...coupled.coupled_decode import decode_record
from ...experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ...engine import native_inputs
from ...particles.source_intervention import journals


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"


def distances(ports, start):
    queue = deque([start])
    found = {start: 0}
    while queue:
        i = queue.popleft()
        for _, j in ports[i]:
            if j not in found:
                found[j] = found[i] + 1
                queue.append(j)
    return found


def measure(work, table):
    native = NativePreparation(work, table, release="20261201-coupled-v2")
    base = native.untreated
    exe = work/"scheduled"
    subprocess.run(["c++", "-std=c++17", "-O3", RUNS/"scheduled.cpp", "-o", exe], check=True)
    known, _ = journals(native, base, exe, work)
    with np.load(archived_run_path(f"level2-seed{native.seed}.npz"), allow_pickle=False) as archive:
        if not np.array_equal(base, archive["primary_rows"]) or not np.array_equal(known, archive["first_receipts"]):
            raise ValueError("Untreated preparation or scheduled journals differ from the registered run")
    ports, _ = native_inputs(native.graph, native.reverse, base)
    active = np.flatnonzero((base[:,22] == 1) & (base[:,2] == 1)).tolist()
    receivers = active[:2]
    radius = {r: distances(ports, r) for r in receivers}
    candidates = sorted((radius[receivers[0]][i], i) for i in active if i not in receivers
                        and all(i in radius[r] and radius[r][i] >= 2 for r in receivers)
                        and not (base[i,44] & 2))
    sources = []
    seen = set()
    for d, i in candidates:
        if d not in seen:
            sources.append(i)
            seen.add(d)
        if len(sources) == 2:
            break
    assert receivers == [5,14] and sources == [99,74]
    schema = json.loads((HERE.parents[1]/"coupled/row_schema.json").read_text())

    def terminal(rows, owner):
        return decode_record(rows[owner].tobytes(), schema=schema)["terminal"]

    receivers_report = {}
    for r in receivers:
        got = known[r] != 65535
        assert set(np.flatnonzero(got)) == set(radius[r]) and all(known[r,i] >> 4 == d for i,d in radius[r].items())
        receivers_report[r] = {
            "baseline_terminal": terminal(base,r), "origins": int(got.sum()),
            "last_productive_version": max(radius[r].values()), "seal": max(radius[r].values())+1,
            "local_trial_analyzer_positive_control_changes": 0,
        }
    # Sweep all locally admitted trial/analyzer settings as a detector-function control.
    for blade in range(24):
        idle = native.run({r: (-1,0,blade,-1) for r in receivers})
        for trial in range(1,157):
            arm = native.run({r: (-1,trial,blade,-1) for r in receivers})
            for r in receivers:
                changed = not np.array_equal(arm[r,31:33], idle[r,31:33])
                receivers_report[r]["local_trial_analyzer_positive_control_changes"] += int(changed)
    report = []
    for source in sources:
        source_terminal = terminal(base, source)
        outgoing = int(native.graph[source, base[source,23]])
        back = int(native.reverse[source, base[source,23]])
        test = {
            "source": source, "booked_destination": outgoing, "source_analyzer": source_terminal["held_code_analyzer"],
            "source_trials_with_changed_held_outcome": [], "source_trials_with_changed_booked_peer_copy": [],
            "receivers": {r: {"distance": radius[r][source],
                              "initial_load_report_version": int(known[r,source] >> 4),
                              "initial_load_report_value": int(known[r,source] >> 2 & 3),
                              "remote_trial_analyzer_pairs": 0, "changed_entire_material_rows": 0}
                          for r in receivers},
        }
        for blade in range(24):
            tuning = {r: (-1,-1,blade,-1) for r in receivers}
            idle = native.run({**tuning, source: (-1,0,-1,-1)})
            for trial in range(1,157):
                arm = native.run({**tuning, source: (-1,trial,-1,-1)})
                # Home loads, primary reciprocal acquisitions and enrollment are the entire
                # domain of the journal recursion. Equality fixes all subsequent versions.
                if not np.array_equal(arm[:,:14], base[:,:14]):
                    raise ValueError("Unexpected change to common v3 inputs")
                if blade == 0:
                    if not np.array_equal(arm[source,31:33], idle[source,31:33]):
                        test["source_trials_with_changed_held_outcome"].append(trial)
                    if arm[outgoing,37+back] != idle[outgoing,37+back]:
                        test["source_trials_with_changed_booked_peer_copy"].append(trial)
                for r in receivers:
                    stats = test["receivers"][r]
                    stats["remote_trial_analyzer_pairs"] += 1
                    stats["changed_entire_material_rows"] += int(not np.array_equal(arm[r], idle[r]))
        if test["source_trials_with_changed_held_outcome"] != test["source_trials_with_changed_booked_peer_copy"]:
            raise ValueError("Source and booked immediate receiver disagree on the changed stock outcomes")
        # Source phase-control outcome is deterministic for the uncopied sources selected above.
        arms = [native.run({source: (-1,-1,-1,k)}) for k in (0,1)]
        test["source_phase_reunion"] = [terminal(a,source)["signed_collar_control"]["positive_reunion"] for a in arms]
        test["changed_material_owners_on_phase_reversal"] = np.flatnonzero(np.any(arms[0] != arms[1],axis=1)).tolist()
        for a in arms:
            h, _ = journals(native, a, exe, work)
            if not np.array_equal(h, known):
                raise ValueError("Phase reversal unexpectedly changed a journal")
        report.append(test)
    # Previously observed source-and-peer control selected independently of the
    # present two receivers. Vary their analyzers while fixing the source at 23.
    emitted = {"source": 52, "booked_destination": 55, "source_trials": [0,26],
               "source_analyzer": 23, "remote_receiver_material_changes": {r: 0 for r in receivers},
               "source_report_version": {r: radius[r][52] for r in receivers}}
    back = int(native.reverse[52,base[52,23]])
    assert int(native.graph[52,base[52,23]]) == 55
    for blade in range(24):
        tuning = {r: (-1,-1,blade,-1) for r in receivers}
        arms = [native.run({**tuning, 52: (-1,trial,23,-1)}) for trial in (0,26)]
        source_bits = [int(a[52,32]) for a in arms]
        peer_bits = [int(a[55,37+back] & 1) for a in arms]
        if source_bits != [1,0] or peer_bits != source_bits:
            raise ValueError("Earlier source and booked peer positive control did not reproduce")
        for r in receivers:
            emitted["remote_receiver_material_changes"][r] += int(not np.array_equal(arms[0][r], arms[1][r]))
        if blade == 0:
            emitted["recorded_corrected_bits_at_source_and_booked_peer"] = source_bits
            for a in arms:
                h, _ = journals(native, a, exe, work)
                assert np.array_equal(h, known)
    swapped = [native.run({sources[0]:(v,-1,-1,-1), sources[1]:(2-v,-1,-1,-1)}) for v in (0,2)]
    histories = [journals(native, rows, exe, work)[0] for rows in swapped]
    sharp = {}
    for r in receivers:
        changed = np.flatnonzero(histories[0][r] != histories[1][r]).tolist()
        assert sorted(sources) == changed
        sharp[r] = {i: [{"version": int(h[r,i] >> 4), "sharp_load": int(h[r,i] >> 2 & 3),
                         "incoming_slot": int(h[r,i] & 3)} for h in histories] for i in sources}
    return {"release": "20261201-versioned-v3", "level": 2, "seed": native.seed,
            "material_sha256": native.untreated_hash, "response_table_sha256": TABLE_HASH,
            "journal_sha256": sha256(known.tobytes()).hexdigest(), "primary_receiver": receivers[0],
            "replication_receiver": receivers[1],
            "selection": "First two held-stock owners with acquired detectors by native ID. Sources are the lowest eligible uncopied held-stock owners at the two nearest distinct enrolled distances from receiver 1 (native 5), at least two hops from each receiver. Selection uses geometry and booking fields.",
            "receivers": receivers_report, "remote_source_tests": report, "booked_pulse_emitter_control": emitted,
            "swapped_initial_sharp_load_control": sharp,
            "timing_interface": "The material clock reads its booked round trip. The versions of sharp reports have no paired material-clock sampling or range measurement.",
            "trial_menu": "156 non-idle local port-generator or ordered-pair words versus idle for each of 24 receiver code analyzers, plus independent uncopied collar reversal. Fixed native detector draws within comparisons.",
            "scope": "Two prepared sources and two held-code receivers on the registered native sphere. Source settings are booked interventions. Detector menus measure code responses and do not include transverse radiation polarizations."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--output", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        work = Path(folder)
        result = measure(work, args.tables or build_table(work))
    args.output.write_text(json.dumps(result, indent=2)+"\n")
