"""Benchmark and compare the compiled independent-stock Mamenas–Visser replay."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import statistics
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from model.executable_model import carrier
from .. import dynamic_slice as reference
from . import CpuSlice, build_library


RECORDS = ("owners", "words", "sign_banks", "click_words")


def assert_same(left, right):
    for field in RECORDS:
        if not np.array_equal(left[field], right[field]):
            raise ArithmeticError(f"Observer records differ in {field}")


def audit_draws(engine, level, sweeps):
    rows = {0, len(engine.layout.owners) // 2, len(engine.layout.owners) - 1}
    sweeps = {0, sweeps - 1, 2**32 - 1}
    checks = 0
    source = reference.wide_draws(level)
    for sweep in sweeps:
        for row in rows:
            owner = (engine.layout.owners[row],)
            for family, slot, count in ((0, 0, 8), (0, 29, 8), (1, 2, 8), (2, 0, 24)):
                expected = source(sweep, family, slot, owner, count)[0]
                if not np.array_equal(engine.draws(row, sweep, family, slot), expected):
                    raise ArithmeticError(
                        "Addressed SHAKE variates differ from hashlib"
                    )
                checks += count
    return checks


def measure(args, library):
    stamp = perf_counter()
    cfg = reference.read_protocol(args.protocol)
    gateways = (
        reference.archived_gateways(cfg, args.level, carrier.federation(args.level))
        if args.level <= 2
        else reference.certified_gateways(cfg, args.level)
    )
    layout = reference.build_slice(
        cfg, args.level, args.center, args.radius + args.sweeps, gateways
    )
    geometry_seconds = perf_counter() - stamp
    stamp = perf_counter()
    engine = CpuSlice(layout, args.level, library=library)
    prepare_seconds = perf_counter() - stamp
    cells, edges = engine.active_counts(args.sweeps)
    bookings = int(30 * cells.sum() + edges.sum())
    facts = {
        "level": args.level,
        "center": str(args.center),
        "draw_scheme": reference.SCHEME,
        "arm": args.arm,
        "radius": args.radius,
        "sweeps": args.sweeps,
        "protocol_sha256": sha256(args.protocol.read_bytes()).hexdigest(),
        "rotation_table_sha256": sha256(engine.rotations).hexdigest(),
        "kernel_backend": engine.backend,
        "machine": platform.machine(),
        "os": platform.system(),
        "hardware_threads": os.cpu_count(),
        "layout_owners": len(layout.owners),
        "geometry_seconds": geometry_seconds,
        "prepare_seconds": prepare_seconds,
        "bookings": bookings,
        "addressed_variates_checked": audit_draws(engine, args.level, args.sweeps),
        "cpu": [],
    }
    first = None
    for workers in args.threads:
        durations = []
        for _ in range(args.repeats):
            stamp = perf_counter()
            result = engine.evolve(args.radius, args.sweeps, args.arm, threads=workers)
            durations.append(perf_counter() - stamp)
            if first is None:
                first = result
            else:
                assert_same(result, first)
        elapsed = statistics.median(durations)
        facts["cpu"].append(
            {
                "workers": workers,
                "wall_seconds": elapsed,
                "bookings_per_second": bookings / elapsed,
                "samples_seconds": durations,
            }
        )
    if args.compare:
        stamp = perf_counter()
        py = reference.evolve(
            layout,
            args.level,
            args.radius,
            args.sweeps,
            reference.wide_draws(args.level),
            args.arm,
        )
        facts["python_seconds"] = perf_counter() - stamp
        assert_same(result, py)
        facts["matches_python"] = True
    if args.archive:
        with np.load(args.archive, allow_pickle=False) as archive:
            recorded, replayed = (
                {k: src[k] for k in RECORDS} for src in (archive, result)
            )
            replayed["owners"] = [str(owner) for owner in replayed["owners"]]
            assert_same(recorded, replayed)
        facts["matches_archive"] = str(args.archive)
    facts.update(
        {
            "core_owners": len(result["owners"]),
            "endpoint_bank_bytes": result["sign_banks"].size,
            "reader_bits": result["click_words"].size * 12,
            **{
                key: result[key]
                for key in ("minimum_draw_margin", "norm_error", "sector_error")
            },
        }
    )
    if args.output:
        with args.output.open("xb") as stream:
            np.savez(
                stream,
                **{key: result[key] for key in RECORDS[1:]},
                owners=np.array([str(owner) for owner in result["owners"]]),
                metadata=json.dumps(facts),
            )
    return facts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("level", type=int)
    parser.add_argument("center", type=int)
    parser.add_argument("--radius", type=int, default=12)
    parser.add_argument("--sweeps", type=int, default=24)
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 4, 8])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--arm", choices=reference.ARMS, default="native")
    parser.add_argument(
        "--compare", action="store_true", help="Replay with the NumPy reference"
    )
    parser.add_argument(
        "--archive", type=Path, help="Compare all fields against an NPZ"
    )
    parser.add_argument(
        "--library", type=Path, help="Reuse a host-specific compiled library"
    )
    parser.add_argument(
        "--scalar-shake", action="store_true", help="Compile portable SHAKE"
    )
    parser.add_argument("--output", type=Path, help="Write the observer records as NPZ")
    args = parser.parse_args()
    if not 0 <= args.level <= 202 or args.radius < 0 or not 0 < args.sweeps < 2**32:
        parser.error(
            "Use a level from 0 to 202, a nonnegative radius, and positive sweeps"
        )
    if args.repeats < 1 or any(not 0 < n <= 1024 for n in args.threads):
        parser.error("Use positive repetitions and 1 to 1024 workers")
    if args.library and args.scalar_shake:
        parser.error("The reused library specifies its own SHAKE implementation")
    if args.library:
        facts = measure(args, args.library)
    else:
        with TemporaryDirectory(prefix="oph-lss202-") as directory:
            suffix = ".dylib" if sys.platform == "darwin" else ".so"
            stamp = perf_counter()
            lib = build_library(
                Path(directory) / f"kernel{suffix}", scalar_shake=args.scalar_shake
            )
            build_seconds = perf_counter() - stamp
            facts = measure(args, lib)
            facts["compile_seconds"] = build_seconds
    print(json.dumps(facts, indent=2))


if __name__ == "__main__":
    main()
