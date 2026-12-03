"""Test asynchronous set union of agreed v2 gateway receipts on the native pilot.

Pass --rows PILOT_ROWS for the hash-checked 320-observer v2 pilot. When
omitted, the untouched pilot records are regenerated through NativePreparation.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np


HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
sys.path.insert(0, str(CANDIDATE.parents[2]))
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, build_table
from model.candidate_laws.reciprocal_seam.coupled.geometry import pilot_geometry, topology


def digest(item):
    return sha256(json.dumps(item, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def source(rows):
    pilot = pilot_geometry()
    graph, back, _, _ = topology(2, pilot["native_root"])
    primary = json.loads((CANDIDATE / "coupled/pilot-audit.json").read_text())
    if sha256(rows.tobytes()).hexdigest() != primary["full_row_digest"]:
        raise ValueError("Wrong primary records")
    seams, payloads = [], []
    for a in range(len(rows)):
        for s, peer in enumerate(graph[a]):
            b = int(peer)
            if b <= a:
                continue
            t = int(back[a, s])
            left, right = int(rows[a, 4+s]), int(rows[b, 4+t])
            if graph[b, t] != a or left >> 4 != right >> 4 or (left & 3) != ((right >> 2) & 3) or (right & 3) != ((left >> 2) & 3):
                raise ValueError("Invalid joint primary receipt")
            enrolled = rows[a, 7] & (1 << s) and rows[b, 7] & (1 << t)
            if bool(enrolled) != (left >> 4 != 3):
                raise ValueError("Enrollment mismatch")
            if enrolled:
                seams.append((a, b))
                payloads.append([a, s, b, t, left, right])
    return seams, payloads, primary["full_row_digest"]


def branch_witness(a, b, before, additions, ancestors, parents, ends, certificates, root_count):
    def descend(root, tip):
        path = [tip]
        while path[-1] != root:
            path.append(next(p for p in parents[path[-1]] if p == root or (ancestors[p] >> root) & 1))
        return path[::-1]

    for left_fact, left_parent in additions[0]:
        if left_parent < root_count:
            continue
        for right_fact, right_parent in additions[1]:
            if (right_parent < root_count or left_parent == right_parent
                    or set(ends[left_parent]) & set(ends[right_parent])
                    or (ancestors[left_parent] >> right_parent) & 1
                    or (ancestors[right_parent] >> left_parent) & 1):
                continue
            shared = ancestors[left_parent] & ancestors[right_parent]
            split = shared.bit_length() - 1
            if split < root_count:
                continue
            paths = [descend(split, p) for p in (left_parent, right_parent)]
            if set(paths[0][1:]) & set(paths[1][1:]):
                raise ValueError("Interior branch histories overlap")
            full = before[0] | before[1]
            # Remove exactly one newly supplied fact at its sole present endpoint.
            for i, f in enumerate((left_fact, right_fact)):
                control = (before[1-i] & ~(1 << f)) | before[i]
                if full ^ control != 1 << f:
                    raise ValueError("Missing branch necessity")
            path_records = []
            for path, fact, sender, receiver in zip(paths, (left_fact, right_fact), (b,a), (a,b)):
                records = [[parent, child, *certificates[child][parent]]
                           for parent, child in zip(path, path[1:])]
                records.append([path[-1], len(ends), fact, sender, receiver])
                path_records.append(records)
            return {"common_relay": split, "branch_event_paths": paths,
                    "branch_seams": [[ends[e] for e in path] for path in paths],
                    "link_columns": ["supplier_event", "consumer_event", "copied_primary_fact", "sender", "new_recipient"],
                    "writer_link_certificates": path_records,
                    "join_event": len(ends), "join_seam": [a, b], "distinct_new_facts": [left_fact, right_fact],
                    "original_fact_seams": [ends[left_fact], ends[right_fact]],
                    "join_control": "Deleting either previously private incoming fact removes exactly that fact from the two-sided union at this comparison."}
    return None


def replay(seams, owners, order, want_witness=False):
    n = len(seams)
    known = [0] * owners
    writers = [{} for _ in range(owners)]
    ends, heights = list(seams), [0] * n
    ancestors, parents = [0] * n, [[] for _ in seams]
    certificates = [{} for _ in seams]
    local = [[] for _ in known]
    changed = [0] * owners
    for f, (a, b) in enumerate(seams):
        for home in (a, b):
            known[home] |= 1 << f
            writers[home][f] = f
    admission = 0
    witness = None
    while True:
        moved = False
        for gate in order:
            a, b = seams[gate]
            before = known[a], known[b]
            if before[0] == before[1]:
                continue
            after = before[0] | before[1]
            event = len(ends)
            additions = [[(f, writers[peer][f]) for f in members(after ^ before[i])]
                         for i, peer in enumerate((b, a))]
            direct = sorted({p for group in additions for _, p in group})
            if want_witness and witness is None and additions[0] and additions[1]:
                witness = branch_witness(a, b, before, additions, ancestors, parents, ends, certificates, n)
            if want_witness and witness is None:
                receipts = {}
                for group, sender, recipient in zip(additions, (b,a), (a,b)):
                    for f, parent in group:
                        receipts.setdefault(parent, [f, sender, recipient])
                certificates.append(receipts)
            lineage = 0
            for p in direct:
                lineage |= (1 << p) | ancestors[p]
            ancestors.append(lineage)
            parents.append(direct)
            ends.append(seams[gate])
            heights.append(1 + max(heights[p] for p in direct))
            for i, (home, peer) in enumerate(((a,b),(b,a))):
                known[home] = after
                if additions[i]:
                    changed[home] += 1
                for f, p in additions[i]:
                    if f in writers[home] or ends[p].count(peer) != 1 or not ((before[1-i] >> f) & 1):
                        raise ValueError("Copied fact has no authenticated writer or is already known")
                    writers[home][f] = event
                    admission += 1
                local[home].append((gate, before[i], before[1-i], after))
            moved = True
        if not moved:
            break
    graph = nx.Graph()
    graph.add_nodes_from(range(owners))
    graph.add_edges_from(seams)
    components = sorted(nx.connected_components(graph), key=len, reverse=True)
    for component in components:
        expected = sum(1 << f for f, (a, _) in enumerate(seams) if a in component)
        if any(known[i] != expected for i in component):
            raise ValueError("Fixed point differs from component closure")
    return {"strict_commits": len(ends)-n, "new_individual_fact_copies": admission,
            "largest_material_free_fact_copy_receipt_height": max(heights),
            "local_strict_growth_min_median_max": [min(changed),sorted(changed)[owners//2],max(changed)],
            "component_sizes": [len(c) for c in components], "settled_fact_digest": digest(known),
            "ordered_local_receipt_digest": digest(local), "fork_join": witness}, local


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rows", type=Path)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        if args.rows:
            rows = np.fromfile(args.rows, dtype="u1").reshape(320,48)
        else:
            work = Path(tmp)
            rows = NativePreparation(work, build_table(work), release="20261201-coupled-v2").untreated
    seams, payloads, source_hash = source(rows)
    orders = {"forward":list(range(len(seams))), "reverse":list(reversed(range(len(seams))))}
    for seed in range(3):
        order = orders["forward"].copy()
        Random(seed).shuffle(order)
        orders[f"shuffle_{seed}"] = order
    summaries, local = {}, {}
    for name, order in orders.items():
        summaries[name], local[name] = replay(seams, len(rows), order, name == "forward")
    if len({s["settled_fact_digest"] for s in summaries.values()}) != 1:
        raise ValueError("Final fact consensus differs")
    if summaries["forward"]["fork_join"] is None:
        raise ValueError("No certified receipt diamond")
    owner = next(i for i in range(len(rows)) if local["forward"][i][0] != local["reverse"][i][0])
    mismatch = {}
    for name in ("forward","reverse"):
        gate, own, peer, agreed = local[name][owner][0]
        mismatch[name] = {"seam":seams[gate],"owner_before_facts":list(members(own)),
                          "peer_before_facts":list(members(peer)),"agreed_facts":list(members(agreed))}
    result = {"experiment":"Exploratory asynchronous union of enrolled v2 primary receipts",
              "release_input_sha256":source_hash, "owners":len(rows), "enrolled_seams":len(seams),
              "source_fact_sha256":digest(payloads),
              "operation":"Each enrolled endpoint initially holds its jointly measured primary receipts. Compare the two sets on an enrolled seam; if unequal, both retain their union. A changed membership is copied from its peer's last actual writer. A copy receipt is never inserted as a fresh propagated fact.",
              "proof":"In a component every step strictly increases the total number of owners' fact memberships, bounded by the number of owners times the number of origin facts. At a fixed point neighboring owners have equal sets and hence every owner holds the component union. Any run that serves enabled differences to quiescence reaches that unique settled content.",
              "projection":"Individual source facts circulate independently. Whole-commit paths connect shared transfer receipts. The join consumes two different facts; deleting one removes that fact at the join, and leaves the other intact. No fresh measured material or quantum interaction follows from this operation.",
              "history_counterexample":{"owner":owner,"first_signed_overlay_receipt":mismatch},
              "runs":summaries}
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
