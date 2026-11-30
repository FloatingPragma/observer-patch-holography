"""Enroll separate clear receivers using the recorded initial sector words."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from ..sector_scan import __main__ as census


RECEIPT = Path(__file__).with_name("collector-enrollment.json")


def remote_component(graph, connected, donor, receiver, port):
    """Join connected clear patches within cells by recorded clear gateways."""
    topology, words = graph.topology, graph.words
    start = (receiver, int(connected[words[receiver], port]))
    seen = {start}
    frontier = [start]
    directed = 0
    for owner, clear in frontier:
        for slot, raw_port in enumerate(topology.ports[owner]):
            if not (clear >> int(raw_port)) & 1:
                continue
            peer = int(topology.neighbors[owner, slot])
            if peer < 0 or peer == donor or words[peer] == census.MISSING:
                continue
            reciprocal = topology.reverse_slots[owner, slot]
            remote_port = int(topology.ports[peer, reciprocal])
            if (int(words[peer]) >> remote_port) & 1:
                continue
            directed += 1
            node = (peer, int(connected[words[peer], remote_port]))
            if node not in seen:
                seen.add(node)
                frontier.append(node)
    if directed % 2:
        raise ArithmeticError("Remote clear gateways are not reciprocal")
    return seen, directed // 2


def check_ports(graph, connected, donor, receiver, port, compressed, gateways):
    """Check each deposited witness using the direct twelve-port graph."""
    frontier = [(receiver, port)]
    seen = set(frontier)
    directed = 0
    for address in frontier:
        for neighbor in graph.steps(address, 0):
            if neighbor[0] == donor:
                continue
            directed += int(neighbor[0] != address[0])
            if neighbor not in seen:
                seen.add(neighbor)
                frontier.append(neighbor)
    patches = {
        (owner, int(connected[graph.words[owner], slot])) for owner, slot in seen
    }
    if patches != compressed or directed != 2 * gateways:
        raise ArithmeticError("Compressed witness disagrees with the port graph")


def enroll(topology_path, words_path, archive):
    topology, words, histogram = census.read_inputs(topology_path, words_path, archive)
    connected = census.connected_masks()
    graph = census.PortGraph(topology, words)
    marks = np.full(census.MISSING + 1, -1, dtype=np.int8)
    marks[1 << np.arange(12)] = np.arange(12)
    mark_neighbors = [
        sum(1 << port for port in ports) for ports in census.PORT_NEIGHBORS
    ]
    donor_population = np.flatnonzero(marks[words] >= 0)
    core = np.flatnonzero(words != census.MISSING)
    totals = Counter(
        multiple_accessible_clear_gateways=0,
        distinct_remote_clear_components=0,
        two_distinct_components_with_remote_gateway=0,
        disjoint_components_with_at_least_one_interowner_cycle=0,
        two_distinct_components_with_interowner_cycle=0,
    )
    patterns = Counter()
    witnesses = []
    for owner in donor_population:
        source_word = int(words[owner])
        mark = int(marks[source_word])
        outlets = []
        for slot, raw_port in enumerate(topology.ports[owner]):
            port = int(raw_port)
            if port == mark or not (int(connected[source_word, port]) & mark_neighbors[mark]):
                continue
            peer = int(topology.neighbors[owner, slot])
            if peer < 0 or words[peer] == census.MISSING:
                continue
            back = topology.reverse_slots[owner, slot]
            receive = int(topology.ports[peer, back])
            if not (int(words[peer]) >> receive) & 1:
                outlets.append((port, peer, receive))
        if len(outlets) < 2:
            continue

        components = []
        for mouth, peer, receive in outlets:
            entry = (peer, int(connected[words[peer], receive]))
            if any(entry in visited for _, visited, _ in components):
                continue
            visited, gateways = remote_component(graph, connected, owner, peer, receive)
            components.append(((mouth, peer, receive), visited, gateways))

        distinct = len(components)
        extended = sum(gates > 0 for _, _, gates in components)
        cyclic = sum(gates >= len(seen) for _, seen, gates in components)
        patterns[distinct, extended, cyclic] += 1
        totals["multiple_accessible_clear_gateways"] += 1
        totals["distinct_remote_clear_components"] += int(distinct >= 2)
        totals["two_distinct_components_with_remote_gateway"] += int(extended >= 2)
        totals["two_distinct_components_with_interowner_cycle"] += int(cyclic >= 2)
        if distinct >= 2 and cyclic:
            totals["disjoint_components_with_at_least_one_interowner_cycle"] += 1
            receivers = []
            for (mouth, peer, receive), seen, gates in components:
                check_ports(graph, connected, owner, peer, receive, seen, gates)
                receivers.append({
                    "donor_outlet_port": mouth,
                    "receiver_address": graph.address(peer),
                    "receiver_core_row_zero_based": int(np.searchsorted(core, peer)),
                    "receiver_port": receive,
                    "remote_owners": len({target for target, _ in seen}),
                    "remote_clear_gateways": gates,
                    "interowner_cycle_rank": gates - len(seen) + 1,
                })
            witnesses.append({
                "donor_address": graph.address(owner),
                "donor_core_row_zero_based": int(np.searchsorted(core, owner)),
                "marked_port": mark,
                "sector_word": source_word,
                "clear_outlets": len(outlets),
                "receivers": receivers,
            })

    baseline = census.count_marked(graph, connected, histogram)
    interior = baseline["interior_mark_by_accessible_clear_gateways"]
    gateway = baseline["gateway_mark_by_accessible_clear_gateways"]
    expected = sum(interior[2:]) + sum(gateway[2:])
    if expected != totals["multiple_accessible_clear_gateways"]:
        raise ArithmeticError("Double-collector enrollment disagrees with the sector census")

    return {
        "law": "Mamenas–Visser",
        "scope": "initial sector records and certified topology, with no flight or product read",
        "cut": {
            name: archive[name]
            for name in ("level", "center", "radius", "sweeps", "core_owners", "topology_digest")
        },
        "verified_record_digests": {
            name: archive["records_sha256"][name] for name in ("words", "owner_bytes")
        },
        "selection": "Remove the donor cell from the clear graph when testing receiver separation.",
        "singleton_donors": len(donor_population),
        "singletons_with_fewer_than_two_clear_outlets": len(donor_population) - expected,
        "counts": dict(totals),
        "receiver_patterns": [
            {
                "disjoint_components": distinct,
                "components_with_further_gateway": extended,
                "components_with_interowner_cycle": cyclic,
                "donors": donors,
            }
            for (distinct, extended, cyclic), donors in sorted(patterns.items())
        ],
        "cycle_witnesses": witnesses,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("sector_words", type=Path)
    parser.add_argument("run_receipt", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.loads(args.run_receipt.read_text())
    run = receipt["archive"]["run"] if "archive" in receipt else receipt
    result = enroll(args.topology, args.sector_words, run)
    payload = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif payload != RECEIPT.read_text():
        raise SystemExit("Collector enrollment differs from the receipt")
    print(json.dumps(result["counts"], indent=2))


if __name__ == "__main__":
    main()
