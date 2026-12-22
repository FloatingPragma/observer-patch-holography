"""Enumerate native material and shared-sign routes of the 10M cut, sector by sector."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ....row_22.archive_colour_families import measure as archive
from ..sector_scan.__main__ import MISSING, connected_masks, read_inputs

HERE = Path(__file__).resolve().parent
RESULT = HERE / "photon_routes_census.json"


def run(topology, word_file):
    summary = json.loads(archive.RUN.read_bytes())["summary"]
    top, words, _ = read_inputs(topology, word_file, summary)
    core = np.flatnonzero(words != MISSING)
    vectors = law.port_vectors()[0]
    opposite = np.argmax(
        np.all(vectors[:, None, :] == -vectors[None, :, :], axis=2), axis=1
    )
    conn = connected_masks()
    hist = np.zeros((2, 3, 3), dtype=np.int64)
    missing_by_sector = np.zeros(2, dtype=np.int64)
    opposite_count = internal_count = halo_edges = 0
    best = None

    def outgoing(nodes, slot, sector):
        peers = top.neighbors[nodes]
        ports = top.ports[nodes]
        remote_ports = top.ports[peers, top.reverse_slots[nodes]]
        active_ports = ports[np.arange(len(nodes)), slot]
        linked = (conn[words[nodes], active_ports, None] >> ports) & 1
        match = ((words[peers] >> remote_ports) & 1) == sector[:, None]
        eligible = linked.astype(bool) & match & (np.arange(3) != slot[:, None])
        return eligible.sum(axis=1), (words[peers] != MISSING).all(axis=1)

    # The next ring is included for closure of every core owner's single active pair.
    for start in range(0, len(words), 100000):
        nodes = (
            np.flatnonzero(
                top.distance[start : start + 100000] <= summary["radius"] + 1
            )
            + start
        )
        n = top.neighbors[nodes]
        assert (n >= 0).all()
        rev = top.reverse_slots[nodes]
        np.testing.assert_array_equal(
            top.neighbors[n, rev], np.broadcast_to(nodes[:, None], n.shape)
        )
        active = opposite[top.ports[nodes]] != top.ports[n, rev]
        assert (active.sum(axis=1) == 1).all()
        slot = active.argmax(axis=1)
        peer = n[np.arange(len(nodes)), slot]
        halo_edges += int(
            np.count_nonzero((words[nodes] != MISSING) & (words[peer] == MISSING))
        )
        take = (nodes < peer) & (words[nodes] != MISSING) & (words[peer] != MISSING)
        a, b, sl = nodes[take], peer[take], slot[take]
        back = top.reverse_slots[a, sl]
        assert np.all(opposite[top.ports[a, sl]] != top.ports[b, back])
        sa = (words[a] >> top.ports[a, sl]) & 1
        sb = (words[b] >> top.ports[b, back]) & 1
        internal_count += len(a)
        opposite_count += int((sa != sb).sum())
        keep = sa == sb
        a, b, sl, back, sector = (v[keep] for v in (a, b, sl, back, sa))
        x, ca = outgoing(a, sl, sector)
        y, cb = outgoing(b, back, sector)
        complete = ca & cb
        missing_by_sector += np.bincount(sector[~complete], minlength=2)
        np.add.at(hist, (sector[complete], x[complete], y[complete]), 1)
        candidates = np.flatnonzero(complete & (sector == 0) & (x == 2) & (y == 2))
        if candidates.size:
            distances = np.maximum(
                top.distance[a[candidates]], top.distance[b[candidates]]
            )
            winner = candidates[np.lexsort((a[candidates], distances))[0]]
            ranking = (
                int(max(top.distance[a[winner]], top.distance[b[winner]])),
                int(a[winner]),
                int(b[winner]),
            )
            if best is None or ranking < best:
                best = ranking
    assert internal_count == sum(missing_by_sector) + hist.sum() + opposite_count
    assert best is not None
    distance, low, high = best
    pair = {low, high}
    leaves = {int(n) for i in pair for n in top.neighbors[i]} - pair
    assert len(leaves) == 4
    local = pair | leaves
    for i in leaves:
        for k, peer in enumerate(top.neighbors[i]):
            if opposite[top.ports[i, k]] != top.ports[peer, top.reverse_slots[i, k]]:
                local.add(int(peer))
    nodes = sorted(local)
    support = pair | leaves
    witnesses = []
    for leaf in sorted(leaves):
        exclusive = [
            int(q)
            for q in top.neighbors[leaf]
            if q not in support and set(top.neighbors[q]) & support == {leaf}
        ]
        assert exclusive
        witness = min(exclusive, key=lambda q: (q not in local, q))
        witnesses.append(
            [int(np.searchsorted(core, leaf)), int(np.searchsorted(core, witness))]
        )
    desc = []
    links = []
    outside = []
    for idx, i in enumerate(nodes):
        row = int(np.searchsorted(core, i))
        assert core[row] == i
        address = int(top.meta["address_base"]) + int(
            top.address_suffixes[i].view(">u4").item()
        )
        clock_port = next(j for j in range(12) if j not in top.ports[i])
        desc.append(
            {
                "row": row,
                "address": str(address),
                "sector_word": int(words[i]),
                "internal_clock_port": clock_port,
                "role": "donor"
                if i == low
                else "receiver"
                if i == high
                else "leaf"
                if i in leaves
                else "leaf_peer",
            }
        )
        for k, j in enumerate(top.neighbors[i]):
            back = int(top.reverse_slots[i, k])
            p, q = int(top.ports[i, k]), int(top.ports[j, back])
            live = bool(opposite[p] != q)
            if j not in local:
                assert not live
                outside.append([idx, k, p, q])
                continue
            if i < j:
                links.append([idx, nodes.index(int(j)), k, back, p, q, live])
    return {
        "topology_digest": summary["topology_digest"],
        "archived_sector_word_sha256": summary["records_sha256"]["words"],
        "archived_owner_count": len(core),
        "first_collar_checked": int(
            np.count_nonzero(top.distance == summary["radius"] + 1)
        ),
        "maximum_active_degree_each_core_and_first_collar": 1,
        "distinct_core_active_pairs": internal_count,
        "sector_mismatched_core_active_pairs": opposite_count,
        "active_edges_exiting_reported_core": halo_edges,
        "same_sector_pairs_missing_any_exterior_word_by_sector": missing_by_sector.tolist(),
        "complete_same_sector_pairs_by_sector_low_eligible_exits_high_eligible_exits": hist.tolist(),
        "maximal_candidate_selection": "Clear endpoints; both same-sector passive exits internally reachable at each end. Minimize maximum center distance, then lower owner address. No terminal outcomes used.",
        "maximum_center_distance_enrolled_pair": distance,
        "enrolled_owners": desc,
        "enrolled_links": links,
        "exterior_identity_gateways": outside,
        "leaf_and_exclusive_exterior_witness_rows": witnesses,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("topology", type=Path)
    p.add_argument("words", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    d = run(args.topology, args.words)
    if args.write:
        RESULT.write_text(json.dumps(d, indent=2) + "\n")
    elif json.loads(RESULT.read_text()) != d:
        raise SystemExit("route census differs from its receipt")
    print(
        d["complete_same_sector_pairs_by_sector_low_eligible_exits_high_eligible_exits"]
    )
    print([(o["row"], o["role"]) for o in d["enrolled_owners"]])
