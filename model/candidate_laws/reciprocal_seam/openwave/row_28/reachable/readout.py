"""Test the causal support of registered sharp facts and detector copies.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import Counter
from hashlib import file_digest, sha256
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, build_table)
from model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_readout import slice_journal
from model.candidate_laws.reciprocal_seam.engine import native_inputs
from model.candidate_laws.reciprocal_seam.particles.source_intervention import journals


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
ABSENT = 65535
OWNER = 13


def require(ok, message):
    if not ok:
        raise ValueError(message)


def replay_boundary(spec):
    path = archived_run_path(spec["archive"])
    with path.open("rb") as stream:
        require(file_digest(stream, "sha256").hexdigest() == spec["archive_sha256"], "Input digest differs")
    with np.load(path) as archive:
        graph, rows = archive["neighbors"], archive["primary_rows"]
        ports, loads = native_inputs(graph, archive["reverse"], rows)
        first = archive["first_receipts"]
    # Read the journal itself in both directions. Check versions for every
    # receiver; ingress is observer-specific and need not be symmetric.
    for lo in range(0, len(rows), 64):
        forward, backward = first[lo:lo+64], first[:,lo:lo+64].T
        require(np.array_equal(forward >> 4, backward >> 4), "One-way sharp report or unequal first version")
    present = first[OWNER] != ABSENT
    times = first[OWNER] >> 4
    require(np.array_equal((first[OWNER,present] >> 2) & 3, np.asarray(loads)[present]),
            "Delivered value differs from original measurement")
    seen, frontier = {OWNER}, {OWNER}
    opening = []
    for version in range(int(times[present].max()) + 1):
        expected = set(map(int, np.flatnonzero(times == version)))
        require(frontier == expected, "Difference between enrolled reach and actual receipts")
        crossing = [(x,y) for x in frontier for _,y in ports[x] if y not in seen]
        opening.append({"version": version, "new_origins": len(frontier),
                        "seen": len(seen), "enrolled_links_to_unseen_origins": len(crossing)})
        frontier = {y for _,y in crossing}
        seen.update(frontier)
    require(not frontier and len(seen) == int(present.sum()), "Receiver has an open frontier at seal")
    edges_out = sum(int(peer) not in seen for x in seen for peer in graph[x])
    return {"level": spec["level"], "receiver": OWNER, "sphere_observers": len(rows),
            "reachable_sharp_origins": len(seen), "unreachable_sharp_origins": len(rows)-len(seen),
            "reachable_ordered_pairs_with_equal_reverse_first_version": int(np.count_nonzero(first != ABSENT)),
            "unaccepted_physical_gateways_at_final_component_cut": int(edges_out),
            "seal_version": len(opening), "journal_layers": opening,
            "input_archive_sha256": spec["archive_sha256"]}


def interventions(work, table, spec):
    native = NativePreparation(work, table, level=2, seed=spec["seed"], release="20261201-coupled-v2")
    exe = work / "scheduled"
    subprocess.run(["c++", "-O3", "-std=c++17", RUNS/"scheduled.cpp", "-o", exe], check=True)
    base = native.untreated
    baseline, _ = journals(native, base, exe, work)
    with np.load(archived_run_path(spec["archive"])) as archive:
        require(np.array_equal(base, archive["primary_rows"])
                and np.array_equal(baseline, archive["first_receipts"]), "Baseline differs from the original")

    counts = Counter()
    observer = Counter()
    beyond_examples = {}
    for source in range(len(base)):
        original = int(base[source,0])
        opposite = (original + 1) % 3
        rows = native.run({source: (opposite, -1, -1, -1)})
        require(np.array_equal(base[:,7], rows[:,7]), "Preparation changed enrollment")
        delivered, _ = journals(native, rows, exe, work)
        changed = delivered != baseline
        reachable = baseline[:,source] != ABSENT
        require(changed.sum() == reachable.sum() and np.array_equal(changed[:,source], reachable),
                "A changed input was lost, leaked, or changed another tag")
        require(np.array_equal(delivered[reachable,source] >> 4, baseline[reachable,source] >> 4)
                and np.array_equal(delivered[reachable,source] & 3, baseline[reachable,source] & 3)
                and np.all(((delivered[reachable,source] >> 2) & 3) == opposite),
                "Changed loads disagree on value, versions or suppliers")
        counts["tested_source_receiver_pairs"] += len(rows)
        counts["changed_sharp_journal_pairs"] += int(reachable.sum())
        counts["unchanged_sharp_journal_pairs"] += int((~reachable).sum())
        observer["sharp_interventions_visible_to_receiver"] += int(reachable[OWNER])
        observer["remote_sharp_interventions_excluded"] += int(not reachable[OWNER])

        # The decoder exposes both sharp operands even on a declined offer.
        # Separate these reconstructed fields from accepted repair and detector results.
        gateway_change = rows[:,4:7] != base[:,4:7]
        declined = (base[:,4:7] >> 4 == 3) & (rows[:,4:7] >> 4 == 3)
        differences = {
            "declined_operand": np.any(gateway_change & declined, axis=1),
            "accepted_receipt": np.any(gateway_change & ~declined, axis=1),
            "terminal_fields": np.any(rows[:,22:47] != base[:,22:47], axis=1),
            "material_record": np.any(rows != base, axis=1)}
        for name, values in differences.items():
            distant = np.flatnonzero(values & ~reachable)
            counts["out_of_component_changes_" + name] += len(distant)
            if len(distant) and name not in beyond_examples:
                receiver = int(distant[0])
                beyond_examples[name] = {"changed_source": source, "changed_preparation": [original,opposite],
                        "receiver": receiver, "changed_record_byte_offsets":
                        np.flatnonzero(base[receiver] != rows[receiver]).tolist(),
                        "unchanged_journal_at_receiver": bool(np.array_equal(delivered[receiver], baseline[receiver]))}

    booked = np.flatnonzero(base[:,22] == 1)
    active_bits = Counter()
    amplitude_witness = None
    for source in map(int, booked):
        a, b = [native.run({source: (-1, trial, -1, -1)}) for trial in (0,26)]
        forward = int(native.graph[source,base[source,23]])
        back = int(native.reverse[source,base[source,23]])
        pair = base[source,2] == 2
        allowed = {source,forward}
        if pair:
            allowed.add(int(native.graph[source,base[source,3]]))
        actual = set(map(int, np.flatnonzero(np.any(a != b,axis=1))))
        require(actual <= allowed, "Terminal probe leaked to an uninvolved material station")
        ha, _ = journals(native, a, exe, work)
        hb, _ = journals(native, b, exe, work)
        require(np.array_equal(ha,baseline) and np.array_equal(hb,baseline), "Terminal setting changed a journal")
        bits = [int(rr[forward,37+back]) for rr in (a,b)]
        for rr, copy in zip((a,b),bits):
            raw = int(rr[source,35] & 1) if pair else int(rr[source,31])
            corrected = int(rr[source,36] & 1) if pair else int(rr[source,32])
            require(copy == (16 if pair else 8) + 2*raw + corrected, "Terminal copy disagrees with sender")
        active_bits["tested_single_booking_interventions"] += 1
        active_bits["changed_remote_detector_copies"] += int(bits[0] != bits[1])
        if bits[0] != bits[1] and source == 52:
            amplitude_witness = {"source": source, "booked_receiver": forward, "third_observer": OWNER,
                "registered_arm_setting": [0,26], "raw_corrected_receiver_bits":
                [[(b >> 1)&1,b&1] for b in bits],
                "changed_native_records": sorted(actual),
                "sharp_journal_version_at_third_for_source": int(baseline[OWNER,source] >> 4),
                "sharp_journal_version_at_third_for_receiver": int(baseline[OWNER,forward] >> 4),
                "third_full_material_and_journal_identical": OWNER not in actual}
    require(amplitude_witness and active_bits["changed_remote_detector_copies"] > 0, "Missing positive control")
    # Three senders that receiver 13 already read, plus one behind its sealed cut.
    public_sources = [8,20,52]
    private_source = int(np.flatnonzero(baseline[OWNER] == ABSENT)[0])
    senders = [*public_sources, private_source]
    output_classes = {}
    for word in product(range(3), repeat=len(senders)):
        rows = native.run({site: (value,-1,-1,-1) for site,value in zip(senders,word)})
        history, _ = journals(native, rows, exe, work)
        decoded = tuple(map(int, (history[OWNER,public_sources] >> 2) & 3))
        require(decoded == word[:3] and history[OWNER,private_source] == ABSENT, "Wrong payload")
        output = (sha256(history[OWNER].tobytes()).hexdigest(), sha256(rows[OWNER].tobytes()).hexdigest())
        output_classes.setdefault(output, set()).add(word)
    require(len(output_classes) == 27 and all(len(group) == 3 for group in output_classes.values()),
            "Prepared words do not give the 27 predicted observer histories")
    joint = {"receiver": OWNER, "reachable_sender_ids": public_sources, "unreachable_sender_id": private_source,
             "carrier_preparations": 81, "distinct_receiver_material_and_sharp_histories": len(output_classes),
             "preparations_per_identical_receiver_output": 3,
             "scope": "Locally commanded ternary sharp preparations on four sites, with all other draws fixed."}
    return {"sharp_initial_control": dict(counts), "named_observer": dict(observer),
            "outside_sharp_component_examples": beyond_examples,
            "reachable_and_unreachable_joint_preparations": joint,
            "terminal_control": {**active_bits, "changed_sharp_journals": 0,
                                 "example": amplitude_witness}}


def run(table):
    runs = json.loads(archived_run_path("manifest.json").read_text())["runs"]
    closed = [replay_boundary(r) for r in runs]
    with TemporaryDirectory() as directory:
        work = Path(directory)
        controls = interventions(work, table or build_table(work), next(r for r in runs if r["level"] == 2))
    certificate, _, times, _ = slice_journal(archived_run_path("level202-r3000/level202-central.json"))
    require(not certificate["closure_certified"] and int(times.max()) + 1 == certificate["first_halo_version"],
            "Unexpected Level 202 boundary")
    return {"release": "20261201-versioned-v3", "completed_spheres": closed,
            "level2_matched_native_runs": controls, "level202": {
                "receiver": certificate["observer_native_address"], "journal_sha256": certificate["journal_file_sha256"],
                "observed_sharp_origins": len(times), "last_certified_version": int(times.max()),
                "origins_at_last_certified_version": int(np.count_nonzero(times == times.max())),
                "first_reachable_halo_version": certificate["first_halo_version"], "has_closure_seal": False}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--table", type=Path, help="Optional registered detector table")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.table)
    if args.verify:
        require(result == json.loads((HERE/"results.json").read_text()), "Results differ")
    else:
        print(json.dumps(result, indent=2))
