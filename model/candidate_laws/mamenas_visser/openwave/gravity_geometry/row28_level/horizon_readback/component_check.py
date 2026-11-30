"""Bound native single-owner signal reach across the hash-bound LSS202 core."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ....row_11.large_slice.sector_scan.__main__ import (
    PortGraph,
    connected_masks,
    count_gates,
    load_counter,
    read_inputs,
)
from .check import RUN_RECEIPT


def readback(topology_file, words_file):
    run = json.loads(RUN_RECEIPT.read_bytes())["summary"]
    topology, words, _ = read_inputs(topology_file, words_file, run)
    graph = PortGraph(topology, words)
    connected = connected_masks()
    with TemporaryDirectory() as scratch:
        counter = load_counter(scratch)
        components = {
            str(sector): count_gates(counter, graph, connected, sector)
            for sector in (0, 1)
        }
    sectors = {}
    for sector, result in components.items():
        endpoints = result["largest_component_gateway_endpoints"]
        assert endpoints % 2 == 0
        sectors[sector] = {
            "matched_gateways_in_core": result["matched_gateways"],
            "maximum_gateways_in_one_component": endpoints // 2,
            "owners_in_replayed_largest_gateway_component": result["largest_component_owners"],
            "ports_in_replayed_largest_gateway_component": result["largest_component_observed_ports"],
            "independently_reconstructed_cycle_count": result["independently_reconstructed_cycle_count"],
        }
    # Allow one changed-label injection and one final shared gateway read.
    bound = max(s["maximum_gateways_in_one_component"] for s in sectors.values()) + 2
    interior_radius = run["radius"] - bound
    assert interior_radius >= 0
    return {
        "topology_digest": run["topology_digest"],
        "core_sector_words_sha256": run["records_sha256"]["words"],
        "core_owner_bytes_sha256": run["records_sha256"]["owner_bytes"],
        "core_owners": run["core_owners"],
        "core_radius": run["radius"],
        "sectors": sectors,
        "single_owner_signal_maximum_gateway_distance": bound,
        "certified_start_radius": interior_radius,
        "certified_start_owners": int((topology.distance <= interior_radius).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology_file", type=Path)
    parser.add_argument("words_file", type=Path)
    args = parser.parse_args()
    print(json.dumps(readback(args.topology_file, args.words_file), indent=2))


if __name__ == "__main__":
    main()
