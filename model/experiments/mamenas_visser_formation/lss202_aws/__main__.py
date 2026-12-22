"""Package and run a timed LSS 202 job with optional private S3 storage."""

import argparse
from hashlib import file_digest
import io
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tarfile
from time import monotonic
from contextlib import suppress
from urllib.parse import urlsplit


MODULE = "model.experiments.mamenas_visser_formation"
FORMATION = MODULE.replace(".", "/")
LAW = "model/candidate_laws/mamenas_visser"
GATE = f"{LAW}/openwave/gravity_geometry/row28_level/level202_gateway"
REFERENCE = f"{LAW}/openwave/row_11/long_slice"
ROOT = Path(__file__).resolve().parents[4]
INPUTS = ROOT / "lss202_inputs"
SWEEPS = 48
ARCHIVE_SHA256 = "f06bcb23ac369fc6e3c1d07d9b13cfeb32c106a70769fdebc2a915eb81947e04"


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def bundle(protocol, output):
    if sha(protocol) != ARCHIVE_SHA256:
        raise ValueError("Protocol differs from the registered My Passport archive")
    names = [
        "model/__init__.py",
        "model/experiments/__init__.py",
        "model/candidate_laws/__init__.py",
        f"{LAW}/__init__.py",
        f"{LAW}/candidate.py",
        "model/executable_model/__init__.py",
        "model/executable_model/carrier.py",
        "model/executable_model/symmetry.py",
        f"{GATE}/check.py",
        f"{GATE}/source_rules.py",
        f"{GATE}/inputs.json",
        f"{GATE}/reference/boards.py.txt",
        f"{GATE}/reference/bigboard.py.txt",
        f"{REFERENCE}/audit.json",
        f"{REFERENCE}/wide_trajectory.npz",
        *(
            f"{FORMATION}/{name}"
            for name in (
                "dynamic_slice.py",
                "geometry.py",
                "local.py",
                "lss202.py",
                "manifest.json",
                "reader.py",
                "reference.py",
                "sphere_slice.py",
                "lss202_aws/__main__.py",
                "lss202_cpu/__init__.py",
                "lss202_cpu/kernel.cpp",
                "lss202_geometry/topology.py",
                "lss202_records/__init__.py",
                "lss202_records/__main__.py",
            )
        ),
    ]
    # Resolve archived files locally, preserving the original bundle layout.
    source = {
        name: ROOT / name.replace(LAW + "/", "model/archived_laws/mamenas_visser/")
        for name in names
    }
    source["lss202_inputs/protocol.json"] = protocol
    manifest = json.dumps({name: sha(path) for name, path in source.items()}, indent=2)
    with (
        output.open("xb") as stream,
        tarfile.open(fileobj=stream, mode="w:gz") as archive,
    ):
        for name, path in source.items():
            archive.add(path, arcname=name, recursive=False)
        record = tarfile.TarInfo("lss202_inputs/checksums.json")
        payload = manifest.encode()
        record.size = len(payload)
        archive.addfile(record, io.BytesIO(payload))


def command(argv, *, deadline, env):
    remaining = deadline - monotonic()
    if remaining <= 0:
        raise TimeoutError("LSS 202 time allowance exhausted")
    print(
        f"Running {argv[argv.index('-m') + 1] if '-m' in argv[:3] else argv[0]}",
        file=sys.stderr,
        flush=True,
    )
    with subprocess.Popen(
        argv,
        cwd=ROOT,
        env=env,
        stdout=subprocess.PIPE,
        start_new_session=True,
    ) as child:
        try:
            output, _ = child.communicate(timeout=remaining)
        except BaseException:
            with suppress(ProcessLookupError):
                os.killpg(child.pid, signal.SIGKILL)
            raise
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, argv, output=output)
    return output


def count(radius):
    return 1 + 3 * radius * (radius + 1) // 2


def owner_sweeps(radius):
    return sum(count(radius + hop) for hop in range(1, SWEEPS + 1))


def available_memory():
    meminfo = Path("/proc/meminfo")
    if meminfo.is_file():
        for line in meminfo.read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) * 1024
    return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")


def choose_radius(pilot_radius, pilot, *, seconds, memory, disk, upload_rate, maximum):
    geometry, evolution = pilot
    initial = geometry["owners"]
    forecast = {}

    def fits(radius):
        n = count(radius + SWEEPS)
        n_core = count(radius)
        data = n_core * (54 + 37 * SWEEPS)
        factor = n / initial
        # Geometry includes full graph traversal even when certifications can be reused.
        topology_fixed = geometry["command_seconds"] - geometry["certification_seconds"]
        certify = (
            geometry["certification_seconds"]
            * (n - initial)
            / geometry["new_certificates"]
        )
        used_seconds = (
            (topology_fixed + evolution["overhead_seconds"]) * factor
            + certify
            + evolution["evolve_seconds"]
            * (owner_sweeps(radius) / evolution["owner_sweeps"])
            + data / upload_rate
        )
        # Scale the pilot peak and keep allocator and process headroom.
        used_memory = (
            max(geometry["peak_rss_bytes_self"], evolution["peak_rss_bytes"]) * factor
        )
        child_memory = geometry["workers"] * geometry["peak_rss_bytes_children"]
        disk_bytes = data + geometry["archive_bytes"] * factor
        if (
            1.20 * used_seconds > seconds
            or 1.25 * (used_memory + child_memory) > memory
            or disk_bytes > 0.9 * disk
        ):
            return False
        forecast.update(
            core_radius=radius,
            core_owners=n_core,
            initial_owners=n,
            raw_record_bytes=data,
            projected_seconds=used_seconds,
            projected_memory_bytes=int(used_memory + child_memory),
        )
        return True

    limit = maximum if maximum is not None else 2**31 - SWEEPS - 1
    if limit == pilot_radius:
        return pilot_radius, forecast
    lo, hi = pilot_radius, min(pilot_radius * 2, limit)
    while fits(hi):
        if hi == limit:
            return hi, forecast
        lo, hi = hi, hi * 2
        hi = min(hi, limit)
    while lo + 1 < hi:
        trial = (lo + hi) // 2
        if fits(trial):
            lo = trial
        else:
            hi = trial
    return lo, forecast


def run(args):
    start = monotonic()
    deadline = start + args.budget_seconds
    scratch = args.work_dir.resolve()
    scratch.mkdir(parents=True, exist_ok=False)
    protocol = args.protocol.resolve()
    checksums = INPUTS / "checksums.json"
    if checksums.exists():
        for name, expected_digest in json.loads(checksums.read_bytes()).items():
            if sha(ROOT / name) != expected_digest:
                raise ValueError(f"Packaged source checksum differs for {name}")
    center = str(
        json.loads((ROOT / REFERENCE / "audit.json").read_bytes())["level202"]["center"]
    )
    reference = ROOT / REFERENCE / "wide_trajectory.npz"
    library = scratch / "kernel.so"
    env = {
        **os.environ,
        **{
            n: "1"
            for n in (
                "OPENBLAS_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS",
                "OMP_NUM_THREADS",
            )
        },
    }
    uploader = None
    if args.upload:
        uploader = urlsplit(args.upload)
        if (
            uploader.scheme != "s3"
            or not uploader.hostname
            or not uploader.path.strip("/")
            or uploader.query
            or uploader.fragment
        ):
            raise ValueError("Use a unique private s3://bucket/prefix for output")

    def stage(*argv):
        return command(list(map(str, argv)), deadline=deadline, env=env)

    def module(name, *argv):
        return stage(sys.executable, "-B", "-m", f"{MODULE}.{name}", *argv)

    def measure(label, radius, previous=None):
        topology = scratch / f"{label}.topology.npz"
        output = scratch / f"{label}.records.npz"
        extra = [] if previous is None else ["--extend", previous]
        start = monotonic()
        geometry = json.loads(
            module(
                "lss202_geometry.topology",
                protocol,
                center,
                radius + SWEEPS,
                topology,
                "--workers",
                args.workers,
                "--compare-reference",
                128,
                *extra,
            )
        )
        geometry["command_seconds"] = monotonic() - start
        (scratch / f"{label}.geometry.json").write_text(
            json.dumps(geometry, indent=2) + "\n"
        )
        start = monotonic()
        evolution = json.loads(
            module(
                "lss202",
                protocol,
                topology,
                library,
                "--radius",
                radius,
                "--sweeps",
                SWEEPS,
                "--threads",
                args.threads,
                "--reference",
                reference,
                "--output",
                output,
            )
        )
        evolution["command_seconds"] = monotonic() - start
        evolution["overhead_seconds"] = (
            evolution["command_seconds"] - evolution["evolve_seconds"]
        )
        (scratch / f"{label}.run.json").write_text(
            json.dumps(evolution, indent=2) + "\n"
        )
        return geometry, evolution

    def upload(path):
        key = uploader.path.strip("/") + "/" + path.name
        stage(
            "aws",
            "s3",
            "cp",
            "--only-show-errors",
            path,
            f"s3://{uploader.netloc}/{key}",
        )
        remote = stage(
            "aws",
            "s3api",
            "head-object",
            "--bucket",
            uploader.netloc,
            "--key",
            key,
            "--query",
            "ContentLength",
            "--output",
            "text",
        )
        if int(remote) != path.stat().st_size:
            raise OSError(f"Remote size differs for {path.name}")

    def publish(label):
        for suffix in ("topology.npz", "geometry.json", "run.json"):
            upload(scratch / f"{label}.{suffix}")

    stage(
        sys.executable,
        "-B",
        "-c",
        f"from {MODULE}.lss202_cpu import build_library; import sys; build_library(sys.argv[1])",
        library,
    )

    def archive_candidate(label):
        if uploader is None:
            return float("inf")
        path = scratch / f"{label}.records.npz"
        before = monotonic()
        upload(path)
        rate = path.stat().st_size / (monotonic() - before)
        publish(label)
        return rate

    def select(pilot_radius, measured, rate):
        return choose_radius(
            pilot_radius,
            measured,
            seconds=deadline - monotonic() - args.reserve_seconds,
            memory=memory,
            disk=shutil.disk_usage(scratch).free,
            upload_rate=rate,
            maximum=args.max_radius,
        )

    pilot = measure("pilot", args.pilot_radius)
    upload_rate = archive_candidate("pilot")
    memory = available_memory()
    if args.memory_gib is not None:
        memory = min(memory, args.memory_gib * 2**30)
    basis = args.pilot_radius
    label = "pilot"
    radius, forecast = select(basis, pilot, upload_rate)
    if args.calibration_radius is not None and radius >= 2 * args.calibration_radius:
        label = "calibration"
        basis = args.calibration_radius
        pilot = measure(label, basis, previous=scratch / "pilot.topology.npz")
        upload_rate = archive_candidate(label)
        radius, forecast = select(basis, pilot, upload_rate)
    decision = {
        "pilot_radius": args.pilot_radius,
        "selected_radius": radius,
        "forecast_basis_radius": basis,
        "largest_forecast": forecast,
        "available_memory_bytes": memory,
        "available_disk_bytes": shutil.disk_usage(scratch).free,
    }
    (scratch / "plan.json").write_text(json.dumps(decision, indent=2) + "\n")
    print(
        f"Pilot radius {args.pilot_radius}. Selected radius {radius}.",
        file=sys.stderr,
        flush=True,
    )
    if radius > basis:
        previous = scratch / f"{label}.topology.npz"
        label = "full"
        measure(label, radius, previous=previous)
        archive_candidate(label)
    result = {
        **decision,
        "artifact": f"{label}.records.npz",
        "budget_seconds": args.budget_seconds,
    }
    if uploader:
        result["s3_prefix"] = args.upload
    result["wall_seconds"] = monotonic() - start
    (scratch / "complete.json").write_text(json.dumps(result, indent=2) + "\n")
    if uploader:
        upload(scratch / "complete.json")
    print(json.dumps(result, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pack = commands.add_parser("bundle")
    pack.add_argument("protocol", type=Path)
    pack.add_argument("output", type=Path)
    execute = commands.add_parser("run")
    execute.add_argument("work_dir", type=Path)
    execute.add_argument("--protocol", type=Path, default=INPUTS / "protocol.json")
    execute.add_argument("--budget-seconds", type=int, default=3600)
    execute.add_argument("--reserve-seconds", type=int, default=90)
    execute.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    execute.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    execute.add_argument("--pilot-radius", type=int, default=258)
    execute.add_argument("--calibration-radius", type=int)
    execute.add_argument("--max-radius", type=int)
    execute.add_argument("--memory-gib", type=int)
    execute.add_argument("--upload")
    args = parser.parse_args()
    if args.command == "bundle":
        bundle(args.protocol, args.output)
    else:
        if min(args.workers, args.threads) < 1 or args.threads > 1024:
            parser.error(
                "Specify positive geometry workers and 1 to 1024 simulation threads"
            )
        if args.pilot_radius < 16 or (
            args.max_radius is not None and args.max_radius < args.pilot_radius
        ):
            parser.error(
                "Choose at least radius 16 for the pilot and a maximum at least that large"
            )
        if (
            args.calibration_radius is not None
            and args.calibration_radius <= args.pilot_radius
        ):
            parser.error("Choose a calibration radius larger than the first pilot")
        if args.reserve_seconds < 0 or args.budget_seconds <= args.reserve_seconds:
            parser.error("The positive job budget must exceed the nonnegative reserve")
        try:
            run(args)
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            parser.exit(1, f"LSS 202 job ended. {exc}\n")


if __name__ == "__main__":
    main()
