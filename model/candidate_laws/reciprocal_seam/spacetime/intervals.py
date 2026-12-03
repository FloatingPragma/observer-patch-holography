"""Count closed intervals between two commits of observer 0 in saved v3 journals.

The read-from menu contains each commit's own preceding snapshot and the
peer snapshots that supplied newly appended observations. It excludes service
polls and redundant deliveries. It uses no spatial or clock coordinates.
"""
from functools import cache
from hashlib import file_digest
from itertools import combinations
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RUNS = HERE.parent / "runs"
SPANS = (4, 8, 16, 32)


def measures(parents, tip):
    """Restrict the past of the tip to the future of (0, 0)."""
    past = {tip}
    todo = [tip]
    while todo:
        here = todo.pop()
        for p in parents(*here):
            if p not in past:
                past.add(p)
                todo.append(p)

    # The first bit belongs to (0, 0). Each subsequent bit names a genuine
    # interval event. An outside parent cannot transmit interval ancestry.
    anc = {(0, 0): 1}
    layer_sizes = [0] * (tip[1]+1)
    layer_sizes[0] = 1
    ordered_pairs = 0
    witness = None
    layer_examples = {}
    for here in sorted(past, key=lambda event: (event[1], event[0])):
        if here == (0, 0):
            continue
        bits = 0
        for p in parents(*here):
            bits |= anc.get(p, 0)
        if not bits:
            continue
        ordered_pairs += bits.bit_count()
        anc[here] = bits | (1 << len(anc))
        version = here[1]
        layer_sizes[version] += 1
        if witness is None and version in layer_examples:
            witness = [layer_examples[version], here]
        layer_examples[version] = here
    total = len(anc)
    if tip not in anc or sum(layer_sizes) != total or sum(1 for e in anc if e[0] == 0) != tip[1]+1:
        raise ValueError("Broken interval endpoint or local history")
    possible = total * (total-1) // 2
    return {"lower_owner_version": [0, 0], "upper_owner_version": list(tip),
            "closed_interval_size": total, "interior_events": total-2,
            "distinct_owners": len({o for o, _ in anc}), "events_per_version": layer_sizes,
            "strict_comparable_pairs": ordered_pairs, "incomparable_pairs": possible-ordered_pairs,
            "ordering_fraction": ordered_pairs/possible, "incomparable_same_version_witness": witness}


def audit(item):
    path = RUNS / item["archive"]
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != item["archive_sha256"]:
            raise ValueError(f"Archive digest mismatch: {path.name}")
    with np.load(path, allow_pickle=False) as data:
        words = data["first_receipts"]
        graph = data["neighbors"]
        reverse = data["reverse"]
        base = data["primary_rows"]
    checked_tags = 0

    @cache
    def providers(owner):
        nonlocal checked_tags
        row = words[owner]
        reachable = np.flatnonzero(row != 65535)
        recorded = row[reachable]
        versions, ports, values = recorded >> 4, recorded & 3, (recorded >> 2) & 3
        depth = int(versions.max())
        if (np.any(values != base[reachable, 0]) or np.any((ports == 3) != (reachable == owner))
                or np.any((versions == 0) != (reachable == owner))):
            raise ValueError("Origin value or preparation differs")
        rows = [[] for _ in range(depth+1)]
        for slot in range(3):
            use = ports == slot
            if not np.any(use):
                continue
            peer, back = int(graph[owner, slot]), int(reverse[owner, slot])
            if graph[peer, back] != owner or base[owner, 4+slot] >> 4 not in (0, 1) or base[peer, 4+back] >> 4 not in (0, 1):
                raise ValueError("Supplying gateway lacks a reciprocal grant")
            peer_records = words[peer, reachable[use]]
            if (np.any(peer_records == 65535) or np.any((peer_records >> 4)+1 != versions[use])
                    or np.any(((peer_records >> 2) & 3) != values[use])):
                raise ValueError("Supplier failed to record the same value at the preceding version")
            for r in np.unique(versions[use]):
                rows[r].append(peer)
        if any(not parents for parents in rows[1:]):
            raise ValueError("Missing productive commit")
        checked_tags += int(len(reachable)-1)
        return rows

    def parents(owner, version):
        if version == 0:
            return []
        return [(p, version-1) for p in [owner, *providers(owner)[version]]]

    depth = len(providers(0))-1
    intervals = [measures(parents, (0, span)) for span in SPANS if span <= depth]
    # Deleting supplier reads leaves the selected observer's chain. This
    # independently checks event counting, ancestor closure and endpoints.
    for span in SPANS:
        chain = measures(lambda i, r: [(i, r-1)] if r else [], (0, span))
        if chain["closed_interval_size"] != span+1 or chain["incomparable_pairs"] != 0:
            raise ValueError("Single-history control failed")
    # For the shortest archived interval independently enumerate all strict
    # pair paths rather than propagating ancestry bitsets.
    example = {}
    if intervals:
        span = intervals[0]["upper_owner_version"][1]
        all_pasts = {}
        def explicit(event):
            if event not in all_pasts:
                all_pasts[event] = {event}.union(*(explicit(p) for p in parents(*event)))
            return all_pasts[event]
        elements = [e for e in explicit((0, span)) if (0, 0) in explicit(e)]
        count = sum(a in explicit(b) or b in explicit(a) for a,b in combinations(elements, 2))
        if len(elements) != intervals[0]["closed_interval_size"] or count != intervals[0]["strict_comparable_pairs"]:
            raise ValueError("Explicit interval check disagrees")
        if item["level"] == 2:
            ordered = sorted(elements, key=lambda e: (e[1], e[0]))
            example["four_version_example"] = {
                "events_owner_version": ordered,
                "covers_parent_child": [[p,e] for e in ordered for p in parents(*e) if p in elements],
            }
    return {"level": item["level"], "owners": len(words), "observer_0_productive_depth": depth,
            "archive_sha256": item["archive_sha256"], "checked_remote_tags_in_visited_owner_rows": checked_tags,
            "intervals": intervals, **example}


def main():
    manifest = json.loads((RUNS/"manifest.json").read_text())
    result = {"release": manifest["release"], "event": "One originating preparation or one productive local journal commit",
              "relation": "Reflexive transitive closure of own previous version and the authenticated previous versions supplying new readings",
              "selection": "Observer 0 at version zero and versions 4, 8, 16, 32 when productive, on each complete all-owner archive.",
              "local_chain_control": "For every tested span k, deleting supplier reads gives k+1 events and zero incomparable pairs.",
              "shortest_interval_control": "Per run, explicit sets of past events and all unordered pairs verified the bitset count at span four.",
              "runs": [audit(item) for item in manifest["runs"]]}
    (HERE/"intervals.json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
