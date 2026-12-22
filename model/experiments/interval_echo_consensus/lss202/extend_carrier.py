"""Extend a verified level-202 carrier using the same port certificates."""

import argparse
import json
import multiprocessing
from pathlib import Path
from time import perf_counter

from model.experiments.mamenas_visser_formation.dynamic_slice import read_protocol
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import (
    Topology, build_topology, compare_reference,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protocol", type=Path, required=True)
    parser.add_argument("--previous", type=Path, required=True)
    parser.add_argument("--expected-previous", required=True)
    parser.add_argument("--radius", type=int, required=True)
    parser.add_argument("--owners", type=int, required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    # Start independent workers without copying the graph-builder address space.
    multiprocessing.set_start_method("spawn")
    started = perf_counter()
    cfg = read_protocol(args.protocol)
    previous = Topology.load(args.previous)
    if previous.digest() != args.expected_previous:
        raise ValueError("Previous carrier differs from the fixed published input")
    topology, receipt = build_topology(
        cfg, int(previous.meta["center"]), args.radius,
        workers=args.workers, previous=previous,
    )
    if len(topology.distance) != args.owners:
        raise ValueError("Certified carrier census differs from the fixed cut")
    receipt["archived_certificates_compared"] = compare_reference(cfg, topology, count=min(128, args.owners))
    topology.save(args.output)
    receipt["archive_bytes"] = args.output.stat().st_size
    receipt["command_seconds"] = perf_counter() - started
    receipt["input_digest"] = args.expected_previous
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
