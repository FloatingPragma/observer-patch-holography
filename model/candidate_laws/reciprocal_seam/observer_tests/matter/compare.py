"""Reverse or remove an isolated strict collar and read the same third observer.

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

from model.candidate_laws.reciprocal_seam.coupled.coupled_decode import decode_record
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, TABLE_HASH, build_table,
)
from model.candidate_laws.reciprocal_seam.particles.measure import face
from model.candidate_laws.reciprocal_seam.particles.source_intervention import journals


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]


def contours(native, rows, a, s):
    b, back = int(native.graph[a, s]), int(native.reverse[a, s])
    first = face(native.graph, native.reverse, rows, a, s)
    second = face(native.graph, native.reverse, rows, b, back)
    outer = first[1:] + second[1:]
    assert all(h[1] == k[0] for h, k in zip(outer, outer[1:] + outer[:1]))
    # Attach each distinct exterior face along the enclosing contour. Cancel
    # every opposite internal edge and verify that the perimeter is one loop.
    extensions = []
    visited = set()
    for origin, dest, _ in outer:
        slot = int(np.flatnonzero(native.graph[dest] == origin).item())
        patch = face(native.graph, native.reverse, rows, dest, slot)
        vertices = frozenset(e[0] for e in patch)
        if vertices in visited:
            continue
        visited.add(vertices)
        perimeter = {}
        for left, right, value in outer + patch:
            if (right, left) in perimeter:
                assert value == -perimeter.pop((right, left))
            else:
                assert (left, right) not in perimeter
                perimeter[left, right] = value
        successor = {left: right for left, right in perimeter}
        assert len(perimeter) == len(successor) == len(set(successor.values()))
        start = min(successor)
        path = [start]
        for _ in range(len(successor)):
            path.append(successor[path[-1]])
        assert path[-1] == start and len(set(path[:-1])) == len(perimeter)
        extensions.append({"enclosing_walk":path, "sum":sum(perimeter.values())})
    return {"signed_face_totals": [sum(e[2] for e in f) for f in (first, second)],
            "outer_sum": sum(e[2] for e in outer), "face_edges": [first, second], "outer_edges": outer,
            "deformed_perimeters":extensions}


def sample(native, a, s, b, receiver, back, rows, exe, work, schema):
    hist, productive = journals(native, rows, exe, work)
    valid = hist[receiver] != 65535
    previous = [int(hist[receiver, o]) for o in (a, b)]
    assert all(word != 65535 for word in previous)

    def cut(i):
        return decode_record(rows[i].tobytes(), schema=schema)

    source, partner, detected = cut(a), cut(b), cut(receiver)
    terminal = source["terminal"]
    compared = next(x for x in detected["terminal"]["receiver_comparison_copies"] if x["slot"] == back)
    readings = [compared["raw_sender_read"], compared["corrected_sender_read"]]
    if source["payload"] == "formed_weak_singlet_half":
        assert terminal["weak_joint_bits"][0]["active"] == readings[0]
        assert terminal["weak_joint_bits"][1]["active"] == readings[1]
        matched = partner["terminal"]["original_partner_read"]
        assert [matched["raw_plus"], matched["corrected_plus"]] == [
            arm["original_partner"] for arm in terminal["weak_joint_bits"]]
    else:
        assert terminal["joint_plus"] == readings
    return {
        "signed_contours_from_participating_seam_records": contours(native, rows, a, s),
        "receiver_material_record": detected, "receiver_material_row_sha256": sha256(rows[receiver]).hexdigest(),
        "source_terminal": terminal, "partner_terminal": partner["terminal"],
        "receiver_completed_journal_sha256": sha256(hist[receiver]).hexdigest(),
        "reach_count": int(valid.sum()), "productive_versions": int(np.max(hist[receiver, valid] >> 4)),
        "seal_version": int(np.max(hist[receiver, valid] >> 4)) + 1,
        "whole_sphere_productive_commits": productive,
        "source_and_partner_entries": [{"origin":o, "value":word>>2 & 3, "version":word>>4,
                                       "supplier":int(native.graph[receiver, word&3]), "slot":word&3}
                                      for o, word in zip((a, b), previous)],
    }


def run(work, table):
    native = NativePreparation(work, table, release="20261201-coupled-v2")
    n = len(native.graph)
    assert n == 320
    with np.load(archived_run_path(f"level2-seed{native.seed}.npz")) as archived:
        assert np.array_equal(native.untreated, archived["primary_rows"])
    quiet_inputs = {i: (1,-1,-1,-1) for i in range(n)}
    quiet = native.run(quiet_inputs)
    assert int(quiet[:, 0].sum()) == n and np.all(quiet[:, 2] == 1)
    schema = json.loads((V3/"coupled/row_schema.json").read_text())
    exe = work/"scheduled"
    subprocess.run(["c++", "-std=c++17", "-O3", V3/"runs/scheduled.cpp", "-o", exe], check=True)
    witness = None
    counts = Counter()
    for a, neighbors in enumerate(native.graph):
        for s, peer in enumerate(neighbors):
            b = int(peer)
            if a >= b:
                continue
            counts["undirected_seams"] += 1
            if quiet[a, 22] != 1:
                continue
            counts["quiet_source_acquired"] += 1
            route = int(quiet[a, 23])
            receiver, back = int(native.graph[a, route]), int(native.reverse[a, route])
            if receiver == b:
                continue
            counts["quiet_receiver_distinct_from_partner"] += 1
            forward = native.run({**quiet_inputs, a:(2,-1,-1,-1), b:(0,-1,-1,-1)})
            reversed_ = native.run({**quiet_inputs, a:(0,-1,-1,-1), b:(2,-1,-1,-1)})
            def admitted(row):
                return row[a,22] == 1 and row[a,2] == 2 and row[a,23] == route and row[a,3] == s
            assert admitted(forward) == admitted(reversed_)
            if not admitted(forward):
                continue
            counts["same_granted_third_receiver_in_all_arms"] += 1
            for rows in (quiet, forward, reversed_):
                assert int(rows[:,0].sum()) == n
                assert np.array_equal(quiet[:,7:22], rows[:,7:22])
                assert np.array_equal(quiet[a,23:31], rows[a,23:31])
            fwd, rev = contours(native, forward, a, s), contours(native, reversed_, a, s)
            assert fwd["signed_face_totals"] == [1,-1] and rev["signed_face_totals"] == [-1,1]
            assert fwd["outer_sum"] == rev["outer_sum"] == 0
            assert fwd["deformed_perimeters"] == rev["deformed_perimeters"]
            assert all(p["sum"] == 0 for p in fwd["deformed_perimeters"])
            counts["deformed_enclosing_walks_checked_in_both_orientations"] += len(fwd["deformed_perimeters"])
            marker = 37 + back
            assert int(quiet[receiver,marker]) >> 3 == 1
            assert int(forward[receiver,marker]) >> 3 == int(reversed_[receiver,marker]) >> 3 == 2
            counts["reversed_orientation_same_receiver_shared_detector_bits"] += int(
                forward[receiver,marker] == reversed_[receiver,marker])
            counts["removed_pair_changes_a_receiver_shared_detector_bit"] += int(
                (quiet[receiver,marker] & 3) != (forward[receiver,marker] & 3))
            if witness is None:
                witness = {"source":a, "partner":b, "source_to_partner_slot":s, "receiver":receiver,
                           "source_to_receiver_slot":route, "receiver_incoming_slot":back,
                           "witness_selection":"First eligible lower-address source and native incident slot, before inspecting detector clicks."}
                witness["arms"] = {label:sample(native, a, s, b, receiver, back, rows, exe, work, schema)
                                   for label,rows in (("two_singles",quiet),("double_then_vacancy",forward),
                                                     ("vacancy_then_double",reversed_))}
    assert witness and counts["undirected_seams"] == 480
    return {"release":"20261201-versioned-v3", "level":2, "owners":n, "seed":native.seed,
            "native_detector_sha256":TABLE_HASH, "kernel_sha256":native.kernel_hash,
            "unmodified_primary_rows_sha256":native.untreated_hash, "matched_seam_census":dict(counts),
            "single_receiver":witness}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--output", type=Path, default=HERE/"result.json")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        work = Path(temp)
        result = run(work, args.tables or build_table(work))
    args.output.write_text(json.dumps(result, indent=2)+"\n")
