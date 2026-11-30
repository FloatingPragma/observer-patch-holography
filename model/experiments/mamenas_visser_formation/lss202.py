"""Run a certified level-202 slice and record both stations' complete readings."""

import argparse
from bisect import bisect_left
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import resource
import sys
from tempfile import NamedTemporaryFile
from time import perf_counter

import numpy as np

from .dynamic_slice import ARMS, SCHEME, read_protocol
from .lss202_cpu import CpuSlice
from .lss202_geometry.topology import (
    LEVEL,
    Topology,
    payload_bytes,
    source_fingerprints,
)


def record_arrays(result):
    return {
        "owner_bytes": np.frombuffer(
            b"".join(owner.to_bytes(52, "big") for owner in result["owners"]),
            dtype=np.uint8,
        ).reshape(-1, 52),
        "words": np.ascontiguousarray(result["words"], dtype="<u2"),
        "sign_banks": np.ascontiguousarray(result["sign_banks"], dtype=np.uint8),
        "click_words": np.ascontiguousarray(result["click_words"], dtype="<u2"),
    }


def compare_reference(path, result):
    with np.load(path, allow_pickle=False) as reference:
        owners = result["owners"]
        rows = []
        for text in reference["owners"]:
            owner = int(text)
            row = bisect_left(owners, owner)
            if row == len(owners) or owners[row] != owner:
                raise ValueError(
                    f"Reference owner {owner} falls outside the reported core"
                )
            rows.append(row)
        sweeps = reference["sign_banks"].shape[0]
        aligned = {
            "words": result["words"][rows],
            "sign_banks": result["sign_banks"][:sweeps, rows, :],
            "click_words": result["click_words"][:sweeps, rows, :],
        }
        for field, values in aligned.items():
            if not np.array_equal(reference[field], values):
                raise ArithmeticError(f"Observer records differ in {field}")
    return {field: int(values.size) for field, values in aligned.items()}


def readout_summary(click_words):
    popcount = np.array([n.bit_count() for n in range(4096)], dtype=np.uint8)
    clicks = {
        "clicks_A": [],
        "clicks_B": [],
        "both": [],
        "same_port_both_in_successive_sweeps": [],
    }
    previous = None
    for station_words in click_words:
        a, b = station_words.T
        both = a & b
        for name, words in (("clicks_A", a), ("clicks_B", b), ("both", both)):
            clicks[name].append(int(popcount[words].sum()))
        if previous is not None:
            clicks["same_port_both_in_successive_sweeps"].append(
                int(popcount[both & previous].sum())
            )
        previous = both
    return clicks


def run(args):
    if args.output is not None and args.output.exists():
        raise FileExistsError(f"Record archive already exists at {args.output}")
    start = perf_counter()
    cfg = read_protocol(args.protocol)
    topology = Topology.load(args.topology)
    if (
        topology.meta["level"] != LEVEL
        or topology.meta["protocol"] != sha256(payload_bytes(cfg)).hexdigest()
        or topology.meta["sources"] != source_fingerprints()
    ):
        raise ValueError(
            "Topology packet differs from the registered geometry sources or protocol"
        )
    if (
        args.radius < 0
        or args.sweeps < 1
        or topology.meta["radius"] < args.radius + args.sweeps
    ):
        raise ValueError(
            "Topology must include the output radius plus one ring per sweep"
        )
    if not 0 < args.threads <= 1024:
        raise ValueError("Use 1 to 1024 threads")
    threads = min(args.threads, len(topology.distance))
    topology_seconds = perf_counter() - start

    start = perf_counter()
    cpu = CpuSlice(topology.as_slice(), LEVEL, library=args.library)
    prepare_seconds = perf_counter() - start
    start = perf_counter()
    result = cpu.evolve(args.radius, args.sweeps, arm=args.arm, threads=threads)
    evolve_seconds = perf_counter() - start

    start = perf_counter()
    arrays = record_arrays(result)
    active_cells, active_edges = cpu.active_counts(args.sweeps)
    owner_sweeps = int(active_cells.sum())
    comparison_banks = 30 * owner_sweeps + int(active_edges.sum())
    outer = topology.meta["radius"]
    receipt = {
        "schema": "oph.mamenas-visser.lss202.records.v1",
        "draw_scheme": SCHEME,
        "level": LEVEL,
        "center": topology.meta["center"],
        "radius": args.radius,
        "halo_radius": outer,
        "sweeps": args.sweeps,
        "arm": args.arm,
        "threads": threads,
        "platform": platform.platform(),
        "topology_digest": topology.digest(),
        "library_sha256": sha256(args.library.read_bytes()).hexdigest(),
        "core_owners": len(result["owners"]),
        "initial_owners": len(topology.distance),
        "owner_sweeps": owner_sweeps,
        "comparison_banks_computed": comparison_banks,
        "load_seconds": topology_seconds,
        "prepare_seconds": prepare_seconds,
        "evolve_seconds": evolve_seconds,
        "owner_sweeps_per_second": owner_sweeps / evolve_seconds,
        "records_sha256": {
            name: sha256(memoryview(array).cast("B")).hexdigest()
            for name, array in arrays.items()
        },
        **{
            name: float(result[name])
            for name in ("norm_error", "sector_error", "minimum_draw_margin")
        },
        **readout_summary(arrays["click_words"]),
    }
    if args.reference is not None:
        receipt["reference_values_compared"] = compare_reference(args.reference, result)
    receipt["summarize_seconds"] = perf_counter() - start
    receipt["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        receipt["peak_rss_bytes"] *= 1024
    if args.output is not None:
        start = perf_counter()
        with NamedTemporaryFile(dir=args.output.parent) as output:
            np.savez(output, **arrays, metadata=json.dumps(receipt, sort_keys=True))
            output.flush()
            os.link(output.name, args.output)
        receipt["write_seconds"] = perf_counter() - start
        receipt["archive_bytes"] = args.output.stat().st_size
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("--radius", type=int, required=True)
    parser.add_argument("--sweeps", type=int, required=True)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--arm", choices=ARMS, default="native")
    parser.add_argument(
        "--reference", type=Path, help="Compare against a dynamic_slice NPZ"
    )
    parser.add_argument(
        "--output", type=Path, help="Write the complete records as an uncompressed NPZ"
    )
    args = parser.parse_args()
    try:
        print(json.dumps(run(args), indent=2))
    except (ArithmeticError, OSError, RuntimeError, ValueError) as exc:
        parser.exit(1, f"Slice refused. {exc}\n")


if __name__ == "__main__":
    main()
