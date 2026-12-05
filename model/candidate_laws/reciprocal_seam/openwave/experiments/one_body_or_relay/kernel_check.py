"""Run the registered release kernel on the registered replica and on each launch replica.

From the RER root, with a C++17 compiler:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/kernel_check.py
    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/kernel_check.py --level 2

The kernel is `coupled/coupled_run.cpp` of release 20261203-electric-seams-v1, compiled by the registered
wrapper `experiments/neutral_current/native_preparation.py` with one home load overridden per launch. The
script compares the kernel's primary record of every owner (home load, settled load, payload class, partner
slot, three gateway words, three ranks) with the sharp replay of reunion_python.py, and the kernel's
registered replica with the archived rows on all 48 bytes. The compiled library, the changed source and the
detector table go to a temporary folder that is removed at the end.
Writes kernel-check.json (Level 1) or kernel-check-level2.json beside this file.
"""
import argparse
import json
import os
import sys
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))
sys.path.insert(1, str(HERE))

import reunion_python as replay  # noqa: E402
from model.candidate_laws.reciprocal_seam import RELEASE  # noqa: E402
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (  # noqa: E402
    NativePreparation, build_table)


def primary_mismatches(rows, sharp, home):
    bad = 0
    for i in range(len(rows)):
        bad += int(rows[i, 0]) != home[i]
        bad += int(rows[i, 1]) != sharp["load"][i]
        bad += int(rows[i, 2]) != sharp["payload"][i]
        bad += int(rows[i, 3]) != sharp["partner"][i]
        for s in range(3):
            bad += int(rows[i, 4 + s]) != sharp["words"][i][s]
            bad += int(rows[i, 8 + 2 * s]) + 256 * int(rows[i, 9 + 2 * s]) != sharp["depth"][i][s]
    return bad


def main(level=1):
    rows, graph, back, ballot, home, offers = replay.read_sphere(level)
    schedule = replay.kernel_order(graph, back, ballot)
    registered = replay.sharp_pass(home, graph, offers, schedule)
    record = next(x for x in json.loads(replay.ROUTES.read_text())["surveys"] if x["level"] == level)
    with TemporaryDirectory(prefix="one-body-or-relay-kernel-") as folder:
        work = Path(folder)
        table = build_table(work)
        table_digest = sha256(Path(table).read_bytes()).hexdigest()
        native = NativePreparation(work, table, level=level, seed=replay.SEED, release=RELEASE)
        geometry_equal = bool(np.array_equal(native.graph, graph) and np.array_equal(native.reverse, back))
        untreated_equal = bool(np.array_equal(native.untreated, rows))
        untreated_bad = primary_mismatches(native.untreated, registered, home)
        total, later_fields, wrong_end = 0, 0, 0
        for item in record["all_launches"]:
            s, delta = item["source"], item["sign"]
            trial_home = list(home)
            trial_home[s] += delta
            kernel_rows = native.run({s: (trial_home[s], -1, -1, -1)})
            sharp = replay.sharp_pass(trial_home, graph, offers, schedule)
            # enrollment, ballots and ranks are those of the registered replica
            later_fields += int(not np.array_equal(kernel_rows[:, 7:22], rows[:, 7:22]))
            difference = np.flatnonzero(kernel_rows[:, 1].astype(int) != rows[:, 1].astype(int)).tolist()
            wrong_end += difference != [item["path"][-1]]
            total += primary_mismatches(kernel_rows, sharp, trial_home) + (difference != [item["path"][-1]])
        kernel_hash = native.kernel_hash
    archive = replay.archive_path(level)
    result = {
        "test": "One body or a relay (row 02, Step 1): the release kernel against the sharp replay of method A",
        "release": RELEASE, "seed": replay.SEED, "level": level,
        "inputs_sha256": {
            "coupled/coupled_run.cpp": kernel_hash,
            "detector table tables.bin": table_digest,
            f"runs/{archive.name}": replay.digest(archive),
            "openwave/row_30/material-routes.json": replay.digest(replay.ROUTES)},
        "kernel_geometry_equals_archive": geometry_equal,
        "kernel_registered_replica_equals_archived_rows_on_all_48_bytes": untreated_equal,
        "registered_replica_primary_mismatches_against_sharp_replay": untreated_bad,
        "launch_replicas": len(record["all_launches"]),
        "kernel_runs": 1 + len(record["all_launches"]),
        "launch_replicas_with_changed_offers_ranks_or_ballots": later_fields,
        "primary_field_mismatches_between_kernel_and_sharp_replay_over_all_launches": total,
        "launches_whose_one_differing_owner_is_not_the_recorded_end_owner": wrong_end,
    }
    name = "kernel-check.json" if level == 1 else f"kernel-check-level{level}.json"
    text = json.dumps(result, indent=1) + "\n"
    (HERE / name).write_text(text)
    print(text, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", type=int, choices=(1, 2), default=1)
    main(parser.parse_args().level)
