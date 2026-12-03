"""Compare observer 13's entire registered record across paired Level 2 preparations.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ..coupled.coupled_decode import decode_record
from ..experiments.neutral_current.native_preparation import NativePreparation, build_table
from .source_intervention import journals


HERE = Path(__file__).resolve().parent
RUNS = HERE.parent / "runs"
OBSERVER = 13


def digest(row):
    return sha256(row.tobytes()).hexdigest()


def arrival(history, native, origin):
    word = int(history[OBSERVER, origin])
    if word == 65535:
        raise ValueError("Selected origin is unreachable")
    version, value_slot = divmod(word, 16)
    value, slot = divmod(value_slot, 4)
    return {"origin": origin, "value": value, "version": version, "slot": slot,
            "supplier": int(native.graph[OBSERVER, slot]), "supplier_version": version - 1}


def compare(native, powers, origins, exe, work):
    rows = [native.run(inputs) for inputs in powers]
    views = [journals(native, r, exe, work)[0] for r in rows]
    kept = views[0][OBSERVER] != 65535
    counts = [dict(origin_count=int(np.count_nonzero(h[OBSERVER] != 65535)),
                   productive_repairs=int(np.max(h[OBSERVER, kept] >> 4)),
                   seal=int(np.max(h[OBSERVER, kept] >> 4)) + 1) for h in views]
    return rows, views, {
        "receiving_observer": OBSERVER, "native_material_row_sha256": [digest(a[OBSERVER]) for a in rows],
        "changed_material_rows": np.flatnonzero(np.any(rows[0] != rows[1], axis=1)).tolist(),
        "changed_journals": int(np.count_nonzero(np.any(views[0] != views[1], axis=1))),
        "local_journal_sha256": [digest(h[OBSERVER]) for h in views], "complete_journal_counts": counts,
        "remote_origin_arrivals": [[arrival(h, native, o) for o in origins] for h in views],
    }


def experiment(work, table):
    native = NativePreparation(work, table, release="20261201-coupled-v2")
    exe = work / "scheduled"
    subprocess.run(["c++", "-O3", "-std=c++17", RUNS/"scheduled.cpp", "-o", exe], check=True)
    with np.load(archived_run_path(f"level2-seed{native.seed}.npz"), allow_pickle=False) as archive:
        reference, _ = journals(native, native.untreated, exe, work)
        if not (np.array_equal(native.untreated, archive["primary_rows"])
                and np.array_equal(reference, archive["first_receipts"])
                and np.array_equal(native.graph, archive["neighbors"])
                and np.array_equal(native.reverse, archive["reverse"])):
            raise ValueError("Baseline differs from the deposited Level 2 run")

    schema = json.loads((HERE.parents[0]/"coupled/row_schema.json").read_text())
    def cuts(row):
        return [decode_record(row.tobytes(), schema=schema, round_cut=k) for k in range(3)]

    neutral, _, collar = compare(native, [{17: (-1,-1,-1,k)} for k in (0,1)], [17], exe, work)
    collar["source_17_collar"] = [cuts(r[17])[-1]["terminal"]["signed_collar_control"] for r in neutral]
    assert collar["changed_material_rows"] == [17] and collar["changed_journals"] == 0
    assert [item["positive_reunion"] for item in collar["source_17_collar"]] == [True, False]

    shared, _, remote = compare(native, [{52: (-1,k,-1,-1)} for k in (0,26)], [52,55], exe, work)
    slot = int(shared[0][52,23])
    peer = int(native.graph[52,slot])
    back = int(native.reverse[52,slot])
    assert peer == 55 and int(native.graph[peer,back]) == 52
    remote["trial_indices"] = [0,26]
    remote["source_52_and_its_peer_55"] = []
    for rows in shared:
        src, dest = cuts(rows[52])[-1]["terminal"], cuts(rows[peer])[-1]["terminal"]
        copy = next(x for x in dest["receiver_comparison_copies"] if x["slot"] == back)
        assert src["joint_plus"] == [copy["raw_sender_read"], copy["corrected_sender_read"]]
        remote["source_52_and_its_peer_55"].append({"analyzer": src["held_code_analyzer"],
            "source_raw_and_corrected": src["joint_plus"], "receiving_slot": back,
            "receiving_copy_raw_and_corrected": [copy["raw_sender_read"], copy["corrected_sender_read"]]})
    assert remote["changed_material_rows"] == [52,55] and remote["changed_journals"] == 0
    assert [a["source_raw_and_corrected"] for a in remote["source_52_and_its_peer_55"]] == [[1,1],[1,0]]
    assert all(np.array_equal(r[OBSERVER], native.untreated[OBSERVER]) for r in neutral + shared)

    sharp, _, positive = compare(native, [{8:(v,-1,-1,-1),20:(2-v,-1,-1,-1)} for v in (2,0)],
                                 [8,20], exe, work)
    assert positive["changed_journals"] == 317 and positive["local_journal_sha256"][0] != positive["local_journal_sha256"][1]
    positive["observer_13_material_payload"] = [cuts(r[OBSERVER])[-1]["payload"] for r in sharp]
    return {"level": 2, "owners": len(reference), "seed": native.seed,
            "observer_13_native_peers": native.graph[OBSERVER].tolist(),
            "observer_13_common_material_cuts_in_detector_tests": cuts(native.untreated[OBSERVER]),
            "source_17_collar": collar, "source_52_shared_detector": remote,
            "sharp_signal_positive_control": positive}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="registered native detector tables.bin")
    parser.add_argument("--output", type=Path, default=HERE/"individual_readout.json")
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        work = Path(scratch)
        result = experiment(work, args.tables or build_table(work))
    args.output.write_text(json.dumps(result, indent=2)+"\n")
