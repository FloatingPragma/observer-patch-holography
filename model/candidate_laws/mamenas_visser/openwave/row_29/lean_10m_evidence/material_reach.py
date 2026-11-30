"""Count the gateways that can carry a change of ordinary delivered polarization."""

import argparse
import gzip
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

from ...row_11.large_slice.sector_scan.__main__ import read_inputs
from ...row_22.archive_colour_families import measure as archive


def gateway_counts(top, words, radius, opposite):
    interior = np.zeros((2, 2), dtype=np.int64)  # turn absent/present, sectors opposite/same
    boundary = np.zeros(2, dtype=np.int64)
    degrees = np.zeros(4, dtype=np.int64)
    collar_degrees = np.zeros(4, dtype=np.int64)
    for start in range(0, len(words), 131072):
        stop = min(start + 131072, len(words))
        rows = np.flatnonzero(top.distance[start:stop] <= radius + 1) + start
        peers = top.neighbors[rows]
        if np.any(peers < 0):
            raise ValueError("Missing neighbor in the core or its first collar")
        back = top.reverse_slots[rows]
        np.testing.assert_array_equal(top.neighbors[peers, back], np.broadcast_to(rows[:, None], peers.shape))
        local_ports = top.ports[rows]
        far_ports = top.ports[peers, back]
        live = opposite[local_ports] != far_ports
        core = top.distance[rows] <= radius
        degrees += np.bincount(live[core].sum(axis=1), minlength=4)
        collar_degrees += np.bincount(live[~core].sum(axis=1), minlength=4)
        peer_core = top.distance[peers] <= radius
        external = core[:, None] & ~peer_core
        boundary += np.bincount(live[external], minlength=2)
        once = core[:, None] & peer_core & (rows[:, None] < peers)
        same = ((words[rows, None] >> local_ports) & 1) == ((words[peers] >> far_ports) & 1)
        interior += np.bincount(2 * live[once] + same[once], minlength=4).reshape(2, 2)
    assert 2 * interior.sum() + boundary.sum() == 3 * degrees.sum()
    return {
        "turn_degree_0_1_2_3_core": degrees.tolist(),
        "turn_degree_0_1_2_3_first_collar": collar_degrees.tolist(),
        "reciprocal_core_edges_opposite_and_same_sector": {
            "antipodal": interior[0].tolist(), "nonantipodal": interior[1].tolist(),
        },
        "core_to_halo_edges_antipodal_nonantipodal": boundary.tolist(),
    }


def center_signs(document, run, top, opposite):
    owners = document["excerpts"]
    archive.verify_excerpt(owners, run["archive"], document["source"])
    center = owners[0]
    base = int(top.meta["address_base"])
    indices = np.flatnonzero(top.distance <= 1)
    by_owner = {int(o["owner"]): o for o in owners}
    nearby = {i: by_owner[base + int.from_bytes(top.address_suffixes[i], "big")] for i in indices}
    center_i, = [i for i in indices if top.distance[i] == 0]
    assert nearby[center_i]["reported_row"] == center["reported_row"]
    def banks(o):
        return np.frombuffer(bytes.fromhex(o["banks_hex"]), dtype="u1").reshape(1000, 33)
    counts = []
    for slot, (port, _) in enumerate(center["gateways"]):
        peer_i = top.neighbors[center_i, slot]
        peer = nearby[peer_i]
        back_slot = top.reverse_slots[center_i, slot]
        peer_port = int(top.ports[peer_i, back_slot])
        observed = banks(center)[:, 30 + slot]
        np.testing.assert_array_equal(observed, banks(peer)[:, 30 + back_slot])
        n = sum(int(mask).bit_count() for mask in observed)
        counts.append({
            "center_port": port, "peer_row": peer["reported_row"], "peer_port": peer_port,
            "antipodal": bool(opposite[port] == peer_port),
            "same_sector": (center["sector_word"] >> port) % 2 == (peer["sector_word"] >> peer_port) % 2,
            "negative_signs": n, "total_signs": observed.size * 8,
            "inferred_mean_squared_overlap": 1 - 2 * n / (8 * observed.size),
        })
    return {
        "links": counts,
        "simultaneous_99_overlap_half_width": 2 * sqrt(log(2 * len(counts) / 0.01) / (2 * 8000)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("words", type=Path)
    args = parser.parse_args()
    run = json.loads(archive.RUN.read_bytes())
    doc = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    summary = run["summary"]
    top, words, _ = read_inputs(args.topology, args.words, summary)
    axes, conjugate = law.port_vectors()
    antipodes = np.all(axes[:, None] == -axes[None, :], axis=2)
    np.testing.assert_array_equal(antipodes.sum(axis=1), np.ones(12))
    opposite = np.argmax(antipodes, axis=1)
    np.testing.assert_array_equal(conjugate, -conjugate[opposite])
    result = gateway_counts(top, words, summary["radius"], opposite)
    result["center_joint_comparison"] = center_signs(doc, run, top, opposite)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
