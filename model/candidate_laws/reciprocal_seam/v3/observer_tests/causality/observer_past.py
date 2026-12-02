"""Export the read-from partial order for a bounded Level 202 observer history."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.clocked_waist_ambiguity import (
    STOP, inventory, relay,
)
from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import (
    RUNS, central_reads, enrolled_graph, level202_rows, require,
)
from model.candidate_laws.reciprocal_seam.v3.engine import _distance_row


HERE = Path(__file__).resolve().parent


def checked_preparation(owner, row, enrolled):
    """Read the owner's sharp preparation from its earliest mutual comparison."""
    peers, own = row(owner)
    depths = []
    for slot, peer in enrolled(owner).items():
        other_peers, other = row(peer)
        back = other_peers.index(owner)
        left, right = int(own[4 + slot]), int(other[4 + back])
        d = int.from_bytes(own[8 + 2*slot:10 + 2*slot], "little")
        reverse_d = int.from_bytes(other[8 + 2*back:10 + 2*back], "little")
        require(peers[slot] == peer and d == reverse_d and d > 0, "Different mutual bookings")
        require((left >> 4) == (right >> 4) and (left >> 4) in (0, 1)
                and (left & 3) == ((right >> 2) & 3)
                and ((left >> 2) & 3) == (right & 3), "Different measured seam outcomes")
        depths.append((d, left & 3))
    require(depths and len({d for d, _ in depths}) == len(depths), "Ambiguous first booking")
    first_value = min(depths)[1]
    require(first_value == int(own[0]) and first_value in (0, 1, 2), "Unmatched home reading")
    return first_value


def authenticate_suppliers(events, parents, depths, row, neighbors, reference_receipts, home):
    """Independently compile first receipts from native ports, authenticated origins and slot ties."""
    owners = sorted(depths)
    index = {owner: i for i, owner in enumerate(owners)}
    loads = [checked_preparation(owner, row, neighbors) for owner in owners]
    # Any path of v hops ending at owner with depth(owner) + v <= STOP lies in this ball.
    ports = [[(s, index[p]) for s, p in sorted(neighbors(o).items()) if p in index] for o in owners]
    peers = [[p for _, p in own] for own in ports]
    rows = {owner: _distance_row(ports, peers, index[owner]) for owner in owners}
    home_versions, home_ports = rows[home]
    own_receipts = {o: (int(home_versions[i]), int(home_ports[i]), loads[i]) for i, o in enumerate(owners)}
    require(own_receipts == reference_receipts, "Compiled first receipts differ from selected receiver")

    paired_readings = 0
    for event in events:
        owner, version = event
        if version == 0:
            continue
        require(depths[owner] + version <= STOP, "Incomplete supplier neighborhood")
        versions, ingress = rows[owner]
        selected = np.flatnonzero(versions == version)
        supplying = {(owner, version-1)}
        for slot, peer in neighbors(owner).items():
            received = selected[ingress[selected] == slot]
            if received.size:
                require(np.all(rows[peer][0][received] == version-1), "Missing prior supplier readings")
                supplying.add((peer, version-1))
                paired_readings += int(received.size)
        require(parents[event] == supplying, "Distance compiler and literal record transfer differ")
    return paired_readings


def summarize(selected, events, covers, ancestry):
    mask = sum(1 << i for i in selected)
    n = len(selected)
    strict_comparisons = sum((ancestry[i] & mask).bit_count() - 1 for i in selected)
    layers = Counter(events[i][1] for i in selected)
    return {
        "events": n, "owners": len({events[i][0] for i in selected}),
        "events_per_version": [layers[v] for v in range(max(layers)+1)],
        "cover_relations": sum(a in selected and b in selected for a, b in covers),
        "strict_comparable_pairs": strict_comparisons,
        "incomparable_pairs": n*(n-1)//2 - strict_comparisons,
    }


def diagram(scope, selected, events, covers):
    ids = {e: i for i, e in enumerate(sorted(selected))}
    return {"scope": scope,
            "nodes": [{"index": i, "owner_offset": events[e][0], "version": events[e][1]}
                      for e, i in ids.items()],
            "covers": [[ids[a], ids[b]] for a, b in covers if a in ids and b in ids]}


def predecessors(tip, successors, count):
    events = sorted({tip, *successors}, key=lambda e: (e[1], e[0]))
    require(len(events) == count, "Incomplete event table")
    parents = {event: set() for event in events}
    for parent, children in successors.items():
        for child in children:
            require(child[1] == parent[1]+1 and parent not in parents[child], "Invalid dependency")
            parents[child].add(parent)
    return events, parents


def measure(material):
    folder = RUNS / "level202-r3000"
    run = json.loads((folder / "level202-central.json").read_text())
    home = int(run["observer_native_address"]) - int(run["key_offset_base"])
    require(STOP < run["first_halo_version"], "Central history reaches the uncertified boundary")
    archived = central_reads(folder / run["journal"], run, max_version=STOP)
    data_row = level202_rows(material, run)
    def row(owner):
        return data_row(np.uint64(owner))
    neighbors = enrolled_graph(row)
    depths = inventory(home, neighbors)
    readings, successors, count, _ = relay(home, depths, row, neighbors, lambda a, b: 0)
    require(readings == archived, "Literal central prefix differs from original receipts")
    # relay supplies the literal productive snapshot reads. Its flight parameter controls
    # optional deadline checks; it never enters the event relation.
    tip = (home, STOP)
    events, parents = predecessors(tip, successors, count)
    index = {event: i for i, event in enumerate(events)}
    paired = authenticate_suppliers(events, parents, depths, row, neighbors, archived, home)
    ancestry = []
    covers = []
    for i, event in enumerate(events):
        bits = 1 << i
        for parent in sorted(parents[event]):
            j = index[parent]
            bits |= ancestry[j]
            covers.append([j, i])
        ancestry.append(bits)
    require(ancestry[index[tip]].bit_count() == count, "Events outside the selected observer past")
    root_mask = 1 << index[(home, 0)]
    summaries = []
    display = {}
    display_past = {}
    for version in (4, 8, STOP):
        past_mask = ancestry[index[(home, version)]]
        past = {i for i in range(count) if past_mask & (1 << i)}
        diamond = {i for i in past if ancestry[i] & root_mask}
        summaries.append({"tip_version": version, "tip_past_including_tip": summarize(past, events, covers, ancestry),
                          "closed_interval_from_home_preparation": summarize(diamond, events, covers, ancestry)})
        if version == 4:
            display = diagram("Closed read-from interval from central preparation to central version 4.",
                              diamond, events, covers)
            display_past = diagram("Every read-from ancestor of central version 4, including the tip.",
                                   past, events, covers)
            # Independent reachability check on the entire display past, including
            # remote preparations outside the closed central interval.
            for i in past:
                pending = [events[i]]
                visited = set()
                while pending:
                    event = pending.pop()
                    if event not in visited:
                        visited.add(event)
                        pending.extend(parents[event])
                require({index[e] for e in visited} == {j for j in past if ancestry[i] & (1 << j)},
                        "Explicit read-from traversal differs from the bitset count")
    # A chain-only projection must have a unique comparable orientation per pair.
    spine = {i for i, e in enumerate(events) if e[0] == home}
    spine_stats = summarize(spine, events, covers, ancestry)
    require(spine_stats["events"] == STOP+1 and spine_stats["incomparable_pairs"] == 0,
            "Receiver's local commits are not ordered")

    peer = neighbors(home)[0]
    peer_depths = inventory(peer, neighbors)
    peer_readings, peer_successors, peer_count, _ = relay(peer, peer_depths, row, neighbors, lambda a,b: 0)
    peer_events, peer_parents = predecessors((peer, STOP), peer_successors, peer_count)
    peer_paired = authenticate_suppliers(peer_events, peer_parents, peer_depths, row, neighbors, peer_readings, peer)
    shared = parents.keys() & peer_parents.keys()
    require(all(parents[event] == peer_parents[event] for event in shared), "Disagreement on shared dependencies")
    require(all(parents[event] <= shared for event in shared), "Intersection of pasts is not downward closed")
    comparison = {
        "second_receiver_offset": peer, "choice": "Receiver enrolled at central slot 0.",
        "tip_version_for_each_receiver": STOP,
        "second_receiver_first_receipts_replayed": len(peer_readings),
        "second_receiver_paired_supplier_origin_deliveries": peer_paired,
        "second_tip_past_including_tip": peer_count, "shared_events": len(shared),
        "shared_covers_verified_on_both": sum(len(parents[event]) for event in shared),
        "center_only_events": count - len(shared), "second_receiver_only_events": peer_count - len(shared),
        "source": "Both receivers independently replay the same primary material. The release also stores the central receiver's first-arrival journal.",
    }
    full_order = {"schema": "reciprocal-seam-v3.observer-read-from.v1", "key_offset_base": run["key_offset_base"],
                  "center_offset": home, "tip_version": STOP,
                  "events_owner_offset_and_version": events, "covers_earlier_later_indices": covers}
    encoded = (json.dumps(full_order, separators=(",", ":")) + "\n").encode()
    receipt = {
        "schema": "reciprocal-seam-v3.observer-past-audit.v1", "center_offset": home,
        "native_address": run["observer_native_address"], "first_halo_version": run["first_halo_version"],
        "archive_sha256": run["journal_file_sha256"],
        "material_sha256": {k: run["inputs_sha256"][k] for k in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        "order_uncompressed_json_sha256": sha256(encoded).hexdigest(),
        "archived_central_first_receipts_verified": len(archived), "replayed_paired_supplier_origin_deliveries": paired,
        "own_previous_version_edges": sum(events[a][0] == events[b][0] for a,b in covers),
        "supplier_previous_version_edges": sum(events[a][0] != events[b][0] for a,b in covers),
        "receiver_chain": spine_stats, "by_tip": summaries, "neighbor_view": comparison,
        "display": display, "display_past": display_past,
        "provenance": "The central archive stores initial origin, load, first ingress and version. Remote commits and their suppliers are deterministic replays on reciprocally verified primary readings and enrollment. Each remote edge has at least one new origin on the cited supplier version. Local edges carry the receiver's preceding snapshot.",
        "relation": "Strict transitive closure of productive read-from edges. Every edge advances one local version, so each is a cover. Ordering excludes redundant polling, readiness dependencies and wall-clock dispatch. Version is the journal index.",
    }
    return receipt, encoded


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    require(not (args.write and args.verify), "Choose either write or verify")
    receipt, encoded = measure(args.material)
    summary_file = HERE / "observer-past.json"
    order_file = HERE / "observer-past-order.json.gz"
    if args.write:
        summary_file.write_text(json.dumps(receipt, indent=2) + "\n")
        order_file.write_bytes(gzip.compress(encoded, mtime=0))
    elif args.verify:
        require(receipt == json.loads(summary_file.read_text()), "Different receipt")
        require(gzip.decompress(order_file.read_bytes()) == encoded, "Different exported causal set")
    else:
        print(json.dumps(receipt, indent=2))

