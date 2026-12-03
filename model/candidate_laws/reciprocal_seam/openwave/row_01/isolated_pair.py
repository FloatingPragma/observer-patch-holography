"""Enclose one isolated repair and compare both receivers' booked charge readings.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ....reciprocal_seam_history.openwave.row_01.charge_contours import check, contour
from ...electric import primary_comparisons
from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...particles.source_intervention import journals


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
SOURCE, PARTNER, RECEIVER = 14, 17, 15
SEED = 2026120113


def survey(native, rows):
    # Every seam is read in both orientations by the incident stations.
    faces = {}
    core = np.ones(len(rows), dtype=bool)
    for site in range(len(rows)):
        for slot in range(3):
            walk = contour(native.graph, native.reverse, rows, core, site, slot)
            faces[frozenset(a for a, _, _ in walk)] = walk
    increments = {(a, b): value for walk in faces.values() for a, b, value in walk}
    check(len(increments) == 3 * len(rows), "Missing incident seam")
    for (a, b), value in increments.items():
        check(increments[b, a] == -value, "Reciprocal increment disagrees")

    # Enclose the entire path from the two formation sites to the receiving site.
    region = {vertices for vertices in faces if vertices & {SOURCE, PARTNER, RECEIVER}}
    edges = {(a, b) for vertices in region for a, b, _ in faces[vertices]}
    rim = {(a, b) for a, b in edges if (b, a) not in edges}
    successor = dict(rim)
    check(len(successor) == len(rim) == len(set(successor.values())), "Rim branches")
    site = min(successor)
    ordered = []
    while len(ordered) < len(rim):
        other = successor[site]
        ordered.append([site, other, increments[site, other]])
        site = other
        if site == ordered[0][0]:
            break
    check(len(ordered) == len(rim) and site == ordered[0][0], "Rim failed to close")
    check(not ({SOURCE, PARTNER, RECEIVER} & set(successor)), "Rim intersects the tested sites")
    marks = [[a, b, value] for (a, b), value in sorted(increments.items()) if a < b and value]
    return {"reciprocal_seams": len(increments) // 2, "marked_seams": marks,
            "enclosing_rim": ordered, "circulation": sum(value for _, _, value in ordered)}


def charge_readings(native, rows):
    source = rows[SOURCE]
    check(source[2] == 2 and source[22] == 1 and source[34] == 10, "Missing formed Z/Z booking")
    check(native.graph[SOURCE, source[3]] == PARTNER and native.graph[SOURCE, source[23]] == RECEIVER,
          "Partner or receiving address differs")
    back = native.reverse[SOURCE, source[23]]
    raw, corrected = map(int, source[35:37])
    copy = int(rows[RECEIVER, 37 + back])
    held = int(rows[PARTNER, 46])
    check(copy == 16 + 2 * (raw & 1) + (corrected & 1), "Receiver copy differs")
    check(rows[PARTNER, 45] == 2 and held == (raw >> 1) + (corrected & 2), "Partner copy differs")
    return [(copy & 1) - 1, (held >> 1) - 1]


def run(scratch, table):
    native = NativePreparation(scratch, table, level=1, seed=SEED, release="20261201-coupled-v2")
    with np.load(archived_run_path(f"level1-seed{SEED}.npz")) as archive:
        check(np.array_equal(native.untreated, archive["primary_rows"]), "Unchanged native run differs")
    executable = scratch / "scheduled"
    subprocess.run(["c++", "-std=c++17", "-O3", RUNS / "scheduled.cpp", "-o", executable], check=True)
    singles = {i: (1, 0, -1, -1) for i in range(len(native.graph))}
    quiet = survey(native, native.run(singles))
    check(not quiet["marked_seams"], "Marked singleton control")
    orientations = []
    for first, second in [(2, 0), (0, 2)]:
        inputs = {**singles, SOURCE: (first, 0, -1, -1), PARTNER: (second, 0, -1, -1)}
        idle = native.run(inputs)
        perimeter = survey(native, idle)
        check(perimeter["marked_seams"] == [[SOURCE, PARTNER, (first - second) // 2]],
              "Unexpected signed mark on the sphere")
        check(perimeter["enclosing_rim"] == quiet["enclosing_rim"], "Exterior rim changed")
        idle_charge = charge_readings(native, idle)
        check(sum(idle_charge) == -1, "Idle singlet does not give one charged component")
        history, commits = journals(native, idle, executable, scratch)
        pulses = [idle_charge]
        for trial in range(1, 157):
            rows = native.run({**inputs, SOURCE: (first, trial, -1, -1)})
            check(np.array_equal(idle[:, :29], rows[:, :29]), "Primary receipts or booking changed")
            alternate, updates = journals(native, rows, executable, scratch)
            check(updates == commits and np.array_equal(history, alternate), "Sharp journal changed")
            pair = charge_readings(native, rows)
            if trial == 26:
                idle_electric, _, _ = primary_comparisons(native.graph, native.reverse, idle, observer=SOURCE)
                driven_electric, _, _ = primary_comparisons(native.graph, native.reverse, rows, observer=SOURCE)
                check(idle_electric == driven_electric, "Primary seam comparison changed under terminal setting")
                check(idle_charge == [-1, 0] and pair == [-1, -1], "Terminal charge contrast changed")
            pulses.append(pair)
        counts = Counter(tuple(pair) for pair in pulses)
        changed = [trial for trial, pair in enumerate(pulses) if pair != idle_charge]
        orientations.append({"initial_loads": [first, second], "survey": perimeter,
                             "idle_receiver_partner_charges": idle_charge,
                             "registered_trials_including_idle": len(pulses),
                             "trial_counts_receiver_partner": {str(k): v for k, v in sorted(counts.items())},
                             "trial_ids_changing_joint_reading": changed,
                             "productive_updates": commits, "journal_sha256": sha256(history.tobytes()).hexdigest()})
    return {"level": 1, "observers": len(native.graph), "seed": SEED,
            "source_partner_receiver": [SOURCE, PARTNER, RECEIVER],
            "native_baseline_sha256": native.untreated_hash, "table_sha256": sha256(table.read_bytes()).hexdigest(),
            "singleton_control": quiet, "orientations": orientations}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        scratch = Path(folder)
        result = run(scratch, args.table or build_table(scratch))
    if args.verify:
        check(result == json.loads((HERE / "isolated_pair.json").read_text()), "Isolated-pair receipt differs")
    else:
        print(json.dumps(result, indent=2))
