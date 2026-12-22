"""Enroll isolated bridges with an identical nonzero clock menu at both ends."""

import argparse
from collections import Counter, deque
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import measure as clocks


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "same_arrival_recoil" / "long-gateway-match.json"
NONNEIGHBOR = clocks.CLASSES.index("nonneighbor")
ANTIPODAL = clocks.CLASSES.index("antipodal")
WINDOW = 65_536
RADIUS = 2_582
CLASSES = np.array(
    [[clocks.CLASSES.index(clocks.orientation(p, q)) for q in range(12)] for p in range(12)],
    dtype=np.uint8,
)
ADJACENCY = tuple(
    tuple(sorted(q if p == first else p for p, q in clocks.law.LABELLING if first in (p, q)))
    for first in range(12)
)


@cache
def clear_relay(word, start, finish):
    seen = {start}
    waiting = deque([(start,)])
    while waiting:
        path = waiting.popleft()
        if path[-1] == finish:
            return path
        for peer in ADJACENCY[path[-1]]:
            if peer not in seen and not (word >> peer & 1):
                seen.add(peer)
                waiting.append(path + (peer,))
    return ()


def ordered_end_pairs(owners, ports):
    start = ports[:2] if owners[0] < owners[1] else ports[1::-1]
    finish = ports[-2:] if owners[-2] < owners[-1] else ports[:3:-1]
    return start, finish


def owner_address(topology, row):
    return str(
        int(topology.meta["address_base"])
        + int.from_bytes(topology.address_suffixes[row], "big")
    )


def run(topology_file, words_file):
    source = json.loads(SOURCE.read_text())
    with np.load(topology_file, allow_pickle=False) as data:
        topology = clocks.Topology(
            json.loads(data["metadata"].tobytes()),
            **{name: data[name] for name in ("address_suffixes", "distance", "neighbors", "reverse_slots", "ports")},
        )
        digest = topology.digest()
        assert digest == data["digest"].item() == source["topology_digest"]
    words = np.fromfile(words_file, dtype="<u2")
    assert sha256(words).hexdigest() == source["sector_words_sha256"]
    distance, neighbor = topology.distance, topology.neighbors
    reverse, port = topology.reverse_slots, topology.ports
    core = np.flatnonzero(distance <= RADIUS)
    assert len(core) == len(words) == source["core_owners"]
    row_for_owner = np.full(len(distance), -1, dtype=np.int32)
    row_for_owner[core] = np.arange(len(core), dtype=np.int32)

    orientations = np.full_like(port, 255)
    interior_degree = np.zeros(4, dtype=np.int64)
    core_degree = np.zeros(4, dtype=np.int64)
    for start in range(0, len(core), WINDOW):
        owner = core[start : start + WINDOW]
        peers, backs = neighbor[owner], reverse[owner]
        assert np.all(peers >= 0)
        np.testing.assert_array_equal(neighbor[peers, backs], np.broadcast_to(owner[:, None], peers.shape))
        np.testing.assert_array_equal(reverse[peers, backs], np.broadcast_to(np.arange(3), peers.shape))
        geometry = CLASSES[port[owner], port[peers, backs]]
        orientations[owner] = geometry
        end = geometry == NONNEIGHBOR
        interior_degree += np.bincount(end.sum(axis=1), minlength=4)
        core_degree += np.bincount((end & (distance[peers] <= RADIUS)).sum(axis=1), minlength=4)
    assert interior_degree.tolist() == [0, len(core), 0, 0]
    nonneighbor = np.argmax(orientations == NONNEIGHBOR, axis=1)

    shortest = np.array([[len(clear_relay(0, p, q)) - 1 for q in range(12)] for p in range(12)])
    relay_lengths = np.zeros((4, 4), dtype=np.int64)
    sector_eligible = 0
    paths = []
    for start in range(0, len(core), WINDOW):
        b = core[start : start + WINDOW]
        incoming = nonneighbor[b]
        a = neighbor[b, incoming]
        ab, ba = port[a, reverse[b, incoming]], port[b, incoming]
        for bridge in range(3):
            c = neighbor[b, bridge]
            valid = (orientations[b, bridge] == ANTIPODAL) & (distance[a] <= RADIUS) & (distance[c] <= RADIUS)
            x, y, z = a[valid], b[valid], c[valid]
            outgoing = nonneighbor[z]
            d = neighbor[z, outgoing]
            valid_core = (distance[d] <= RADIUS) & (x != z) & (x != d) & (y != d)
            labels = np.array([
                ab[valid], ba[valid], port[y, bridge], port[z, reverse[y, bridge]],
                port[z, outgoing], port[d, reverse[z, outgoing]],
            ])[:, valid_core]
            owners = np.array([x, y, y, z, z, d])[:, valid_core]
            relay_lengths += np.bincount(
                4 * shortest[labels[1], labels[2]] + shortest[labels[3], labels[4]],
                minlength=16,
            ).reshape(4, 4)
            words_on_path = words[row_for_owner[owners]]
            eligible = (words_on_path[0] == (np.uint16(1) << labels[0])) & np.all(
                ((words_on_path[1:] >> labels[1:]) & 1) == 0, axis=0
            )
            sector_eligible += int(eligible.sum())
            for nodes, ports, read in zip(owners[:, eligible].T.tolist(), labels[:, eligible].T.tolist(),
                                          words_on_path[:, eligible].T.tolist(), strict=True):
                relay_b = clear_relay(read[1], ports[1], ports[2])
                relay_c = clear_relay(read[3], ports[3], ports[4])
                if relay_b and relay_c:
                    paths.append((nodes, ports, relay_b, relay_c))
    paths.sort(key=lambda row: (len(row[2]) + len(row[3]), row[0], row[1]))
    legs = Counter(1 + len(b) + len(c) for _, _, b, c in paths)
    ordered_matches = Counter()
    candidates = []
    for owners, ports, b, c in paths:
        first, last = ordered_end_pairs(owners, ports)
        assert sorted(first) == sorted(last)
        if first == last:
            ordered_matches[1 + len(b) + len(c)] += 1
        candidates.append({
            "owner_rows": row_for_owner[owners].tolist(),
            "owner_addresses": [owner_address(topology, node) for node in owners],
            "ports": ports,
            "first_internal_relay": b,
            "second_internal_relay": c,
        })
    return {
        "schema": "oph.mamenas-visser.lss202.nonneighbor-clock-bridge.v1",
        "topology_digest": digest,
        "sector_words_sha256": source["sector_words_sha256"],
        "nonneighbor_degree_including_halo": interior_degree.tolist(),
        "nonneighbor_degree_within_core": core_degree.tolist(),
        "directed_four_owner_bridges_by_shortest_geometric_internal_relays": relay_lengths.tolist(),
        "directed_bridge_geometries": int(relay_lengths.sum()),
        "sector_gateway_eligible": sector_eligible,
        "sector_admitted_paths": len(paths),
        "shortest_clear_contact_legs": dict(sorted(legs.items())),
        "identical_ordered_end_generators_by_contact_legs": dict(sorted(ordered_matches.items())),
        "paths": candidates,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("words", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.topology, args.words)
    path = HERE / "bridge-geometry.json"
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("Bridge geometry receipt differs")
    print(json.dumps({key: value for key, value in result.items() if key != "paths"}, indent=2))


if __name__ == "__main__":
    main()
