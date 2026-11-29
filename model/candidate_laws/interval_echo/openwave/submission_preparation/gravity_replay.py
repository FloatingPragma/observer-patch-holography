"""Verify the local OpenWave preparation, then run the selected offline experiments."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import subprocess
import sys
from tempfile import TemporaryDirectory
import time
import zipfile

ROOT = Path(__file__).resolve().parent
SCRIPTS = {
    19: [
        "row_19/replay.py",
        "row_19/particle_replay.py",
        "row_19/relay_population.py",
        "row_19/lensing.py",
        "row_19/population.py",
        "row_19/coverage.py",
        "row_19/native_release.py",
        "row_19/material_flow.py",
        "row_19/ordinary_probes/analyze.py",
        "row_19/regional_reference/replay.py",
        "row_19/regional_reference/lensing.py",
        "row_19/confirmed_visits/replay.py",
        "row_19/extended_sources/replay.py",
        "row_19/disk_gravity/verify.py",
        "row_19/ordinary_passage/replay.py",
        "row_19/ordinary_passage/common_geometry/replay.py",
        "row_19/ordinary_passage/common_geometry/clock_and_range/replay.py",
        "row_19/ordinary_passage/common_geometry/clock_and_range/astronomy.py",
        "row_19/ordinary_passage/common_geometry/clock_and_range/loaded_endpoint/replay.py",
        "row_19/ordinary_passage/common_geometry/clock_and_range/loaded_endpoint/exterior_field/replay.py",
        "row_19/native_readouts.py",
        "row_19/full_network/replay.py",
    ],
    26: ["row_26/exam.py"],
    27: ["row_27/replay.py"],
    28: ["row_28/replay.py", "row_28/verify.py"],
}


def parse_manifest(data):
    result = {}
    for line in data.splitlines():
        digest, name = line.split("  ", maxsplit=1)
        path = PurePosixPath(name)
        if name in result or path.is_absolute() or ".." in path.parts or len(digest) != 64:
            raise ValueError(f"Invalid manifest entry {name!r}")
        result[name] = digest
    return result


def check_directory():
    supplied = parse_manifest((ROOT / "GRAVITY_MANIFEST.sha256").read_text())
    # The workspace also hosts unrelated row submissions. The reviewer archive
    # contains precisely these manifest members plus the manifest itself.
    for name, digest in supplied.items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch: {name}")
    print(f"Verified {len(supplied)} staged files.", flush=True)


def inspect_archive(path, manifest, destination=None):
    with zipfile.ZipFile(path) as archive:
        expected = parse_manifest(archive.read(manifest).decode())
        if set(archive.namelist()) != {*expected, manifest} or len(archive.namelist()) != 1 + len(expected):
            raise ValueError(f"Archive member list changed in {path.name}")
        for name, digest in expected.items():
            blob = archive.read(name)
            if hashlib.sha256(blob).hexdigest() != digest:
                raise ValueError(f"Bad member {name} in {path.name}")
            if destination is not None:
                target = destination / name
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(blob)


def execute(path, verbose):
    start = time.monotonic()
    flags = ["-E", "-s", "-B"] if path.parent.name == "row_27" else ["-I", "-B"]
    result = subprocess.run([sys.executable, *flags, str(path)], cwd=path.parent,
                            capture_output=True, text=True)
    if result.returncode:
        raise SystemExit(f"{path.parent.name}/{path.name} failed:\n{result.stdout}{result.stderr}")
    print(f"Passed {path.parent.name}/{path.name} ({time.monotonic()-start:.1f} s)", flush=True)
    if verbose:
        print(result.stdout.rstrip())
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument("--row", type=int, choices=SCRIPTS)
    scope.add_argument("--headline", action="store_true", help="bounded shared standard-library reductions only")
    parser.add_argument("--verbose", action="store_true", help="print individual experiment outputs")
    args = parser.parse_args()
    check_directory()
    inspect_archive(ROOT / "finite_einstein.zip", "MANIFEST.sha256")
    with TemporaryDirectory() as name:
        tmp = Path(name)
        inspect_archive(ROOT / "gravity_review.zip", "REVIEW_MANIFEST.sha256", tmp)
        for script in ("headline.py", "controls.py"):
            report = execute(tmp / "openwave/interval_echo/gravity" / script, args.verbose)
            if not isinstance(json.loads(report), dict):
                raise ValueError(f"No scientific report from {script}")
    execute(ROOT / "astronomical_budget.py", args.verbose)
    execute(ROOT / "curved_budget.py", args.verbose)
    if args.headline:
        return
    for row in ([args.row] if args.row else SCRIPTS):
        for script in SCRIPTS[row]:
            execute(ROOT / script, args.verbose)


if __name__ == "__main__":
    main()
