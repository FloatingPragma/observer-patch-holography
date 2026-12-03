"""Exhaust single-site extreme-to-single preparations on the buffered v2 batch.

Given a strict matched pair (a,b), replacing a by a single removes its first
match and frees b. At its earliest subsequent compatible enrolled comparison b
can take c, if c has yet to match in the baseline. If c had a later matched
partner, that partner is now free. The changed comparisons form one alternating
path with strictly increasing local service order. An originally unmatched
extreme never affected a baseline guard and its ablation changes no decision.
All emitted nonzero witnesses are also checked by direct whole-batch replay.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import deque
import json
from pathlib import Path

import numpy as np

from level202_primary import require
from level202_succession import EXTERIOR, PrimaryBatch


def native_distances(batch, source, targets):
    todo = deque([source])
    distance = {source: 0}
    remaining = set(targets) - {source}
    while remaining and todo:
        a = todo.popleft()
        for b in map(int, batch.graph[a]):
            if b == EXTERIOR or b in distance:
                continue
            distance[b] = distance[a] + 1
            remaining.discard(b)
            todo.append(b)
    require(not remaining, "Disconnected witness owner")
    return {a: distance[a] for a in targets}


def direct(batch, bins, source):
    """Forward-replay the stored law on the same schedule and compare public receipts."""
    loads = batch.rows[:, 0].copy()
    baseline = loads.copy()
    loads[source] = 1
    changed = []
    for codes in bins[1:]:
        a, slot, b = batch.endpoints(codes)
        old = np.abs(baseline[a].astype(np.int8) - baseline[b]) == 2
        new = np.abs(loads[a].astype(np.int8) - loads[b]) == 2
        require(old == (batch.rows[a, 4 + slot] >> 4 == 1), "Archived guard disagrees")
        for i in np.flatnonzero(old ^ new):
            left, s, right = int(a[i]), int(slot[i]), int(b[i])
            changed.append((left, s, right, int(new[i]), int(loads[left]), int(loads[right])))
        baseline[a[old]] = baseline[b[old]] = 1
        loads[a[new]] = loads[b[new]] = 1
    require(baseline == batch.rows[:, 1], "Settled preparations disagree")
    final_changed = np.flatnonzero(baseline != loads)
    return changed, [(int(a), int(baseline[a]), int(loads[a])) for a in final_changed]


def predict(batch):
    mates = np.flatnonzero(batch.rows[:, 3] < 3)
    slots = batch.rows[mates, 3]
    partners = batch.graph[mates, slots]
    match_depth = np.zeros(batch.n, np.uint16)
    match_depth[mates] = batch.depth[mates, slots]
    require((batch.rows[mates, 4 + slots] >> 4 == 1) & (match_depth[mates] > 0), "Missing original strict receipt")
    # Values indexed by freed owner b. Each contains its later alternative partner c.
    alternative = np.full(batch.n, EXTERIOR, np.uint32)
    continuation = np.full(batch.n, EXTERIOR, np.uint32)
    soonest = np.full(len(mates), 65535, np.uint16)
    for s in range(3):
        peers = batch.graph[mates, s]
        valid = peers != EXTERIOR
        idx = np.flatnonzero(valid)
        b, c = mates[idx], peers[idx]
        d = batch.depth[b, s]
        okay = ((d > match_depth[b]) & (d < soonest[idx])
                & ((match_depth[c] == 0) | (match_depth[c] > d))
                & (np.abs(batch.rows[b, 0].astype(np.int8) - batch.rows[c, 0]) == 2))
        take = idx[okay]
        alternative[mates[take]] = peers[take]
        soonest[take] = d[okay]
    candidates = mates[alternative[mates] != EXTERIOR]
    c = alternative[candidates]
    cont = match_depth[c] > 0
    continuation[candidates[cont]] = batch.graph[c[cont], batch.rows[c[cont], 3]]
    lengths = np.zeros(batch.n, np.uint8)
    interior = np.zeros(batch.n, bool)
    for q in range(int(match_depth[mates].max()), 0, -1):
        b = mates[match_depth[mates] == q]
        if not len(b):
            continue
        a = batch.graph[b, batch.rows[b, 3]]
        lengths[b] = 1
        interior[b] = (batch.core[b] & batch.core[a]) == 1
        novel = b[alternative[b] != EXTERIOR]
        lengths[novel] = 2
        interior[novel] &= batch.core[alternative[novel]] == 1
        more = novel[continuation[novel] != EXTERIOR]
        after = continuation[more]
        require((match_depth[after] > q) & (lengths[after] > 0), "Non-increasing cascade")
        lengths[more] += lengths[after]
        interior[more] &= interior[after]
    return mates, partners, lengths, interior, alternative, continuation


def run(folder):
    batch = PrimaryBatch(folder)
    bins = batch.ordered_seams()
    mates, partners, lengths, interior, alt, cont = predict(batch)
    extreme = batch.rows[:, 0] != 1
    unmatched = extreme & (batch.rows[:, 3] == 255)
    core_sources = batch.core[partners] == 1

    def stats(source_mask, zero_count):
        hist = np.bincount(lengths[mates[source_mask]])
        hist[0] += zero_count
        return {"tested_extreme_sources": int(hist.sum()), "public_decision_changes_from_zero": hist.tolist(),
                "maximum_changed_seams": len(hist) - 1}

    all_sources = stats(np.ones(len(mates), bool), int(unmatched.sum()))
    core_sources_stats = stats(core_sources, int(np.count_nonzero(unmatched & (batch.core == 1))))
    best = int(lengths[mates].max())
    pick = np.flatnonzero((lengths[mates] == best) & interior[mates])
    require(len(pick) > 0, "No all-core maximal path")
    i = int(pick[0])
    source, freed = int(partners[i]), int(mates[i])
    prediction = []
    while True:
        slot = int(batch.rows[freed, 3])
        partner = int(batch.graph[freed, slot])
        prediction.append((min(partner, freed), max(partner, freed), 0))
        if alt[freed] == EXTERIOR:
            break
        other = int(alt[freed])
        prediction.append((min(other, freed), max(other, freed), 1))
        if cont[freed] == EXTERIOR:
            break
        freed = int(cont[freed])
    changed, final = direct(batch, bins, source)
    require(prediction == [(a, b, decision) for a, _, b, decision, _, _ in changed], "Perturbation replay mismatch")
    targets = {a for a, *_ in changed} | {b for _, _, b, *_ in changed}
    hops = native_distances(batch, source, targets)
    control = int(np.flatnonzero(unmatched & (batch.core == 1))[0])
    control_changes, control_final = direct(batch, bins, control)
    require(not control_changes and len(control_final) == 1, "Unmatched control differs")

    return {"release": "20261201-coupled-v2", "seed": batch.summary["seed"],
            "rows_sha256": "83965676b8958bf9deec4bf25e10e0f74b59e8c2f5d9e1e3e5420aeda701d5c7",
            "address_base": batch.geometry["address_base"],
            "intervention": "For each original extreme home separately replace its initial load 0 or 2 by 1. Fix all other loads, enrollments, ballots, native seams and guard. This changes total prepared load by one. Grade the primary shared strict/quiet decisions. Counterfactual results refer to this finite buffered execution.",
            "buffered": all_sources, "sources_in_core": core_sources_stats,
            "witness_columns": ["left_key_offset", "right_key_offset", "left_slot", "right_slot",
                                "book_depth", "original_left_receipt_byte", "original_right_receipt_byte",
                                "perturbed_strict", "perturbed_left_preload", "perturbed_right_preload"],
            "witness_source_offset": int(batch.keys[source]), "witness_original_source_load": int(batch.rows[source, 0]),
            "witness_all_core": bool(all(batch.core[a] == 1 for a in targets)),
            "witness_distinct_owners": len(targets), "witness_maximum_hops_to_any_changed_endpoint": max(hops.values()),
            "witness": [batch.seam_record(a, s) + [decision, x, y] for a, s, b, decision, x, y in changed],
            "witness_changed_final_home_loads": [{"key_offset": int(batch.keys[a]), "old": old, "new": new,
                                                  "hops_from_source": hops[a]} for a, old, new in final],
            "unmatched_control": {"source_offset": int(batch.keys[control]), "source_original_load": int(batch.rows[control, 0]),
                                  "changed_decisions": 0, "changed_final_home_loads": len(control_final)},
            "validation": "All enrolled baseline decisions and settled loads reproduced in direct replay. Perturbed maximal path exactly matched the independently run whole-batch guards and a direct unmatched control gave zero changed decisions."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.folder), indent=2) + "\n")
