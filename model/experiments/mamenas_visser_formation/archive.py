"""Copy complete run files and independently read back a SHA-256 manifest."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import zipfile

import numpy
import scipy
from .geometry import digest
from .summarize import LEVELS

HERE = Path(__file__).resolve().parent
RER = HERE.parents[2]


def bundle(folder, sim):
    target = folder / "source.zip"
    sources = list(
        sorted(
            p
            for p in HERE.iterdir()
            if p.suffix in {".py", ".cpp", ".hpp"} or p.name == "README.md"
        )
    )
    sources += [
        RER / "model" / name
        for name in [
            "__init__.py",
            "experiments/__init__.py",
            "executable_model/__init__.py",
            "executable_model/carrier.py",
            "executable_model/symmetry.py",
            "candidate_laws/__init__.py",
            "archived_laws/mamenas_visser/__init__.py",
            "archived_laws/mamenas_visser/candidate.py",
            "archived_laws/mamenas_visser/SPEC.md",
        ]
    ]
    sources += [
        RER / f"model/executable_model/carriers/FEDERATION_LEVEL{level}.npz"
        for level in range(3)
    ]
    sources += [
        RER / "paper/screen_microphysics_and_observer_synchronization.tex",
        RER / "paper/screen_microphysics_and_observer_synchronization.pdf",
    ]
    # Historical source bundles retain the import paths used by the readers.
    members = {
        "rer/" + p.relative_to(RER).as_posix().replace("model/archived_laws/", "model/candidate_laws/"): p
        for p in sources
    }
    members.update(
        {
            "sim/oph_model_sim/" + n: sim / "oph_model_sim" / n
            for n in ("__init__.py", "boards.py", "bigboard.py")
        }
    )
    if target.exists():
        with zipfile.ZipFile(target) as archive:
            if set(archive.namelist()) != set(members) or any(
                archive.read(n) != p.read_bytes() for n, p in members.items()
            ):
                raise FileExistsError(
                    "Existing source bundle differs from this execution"
                )
    else:
        with zipfile.ZipFile(target, "x", compression=zipfile.ZIP_DEFLATED) as archive:
            for name, path in members.items():
                archive.write(path, name)
    return target


def transfer(source, dest):
    fd = os.open(dest, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        return copy_checked_prefix(source, dest)
    finally:
        os.close(fd)


def copy_checked_prefix(source, dest):
    final = dest / source.name
    if final.exists():
        h = digest(source)
        if source.stat().st_size != final.stat().st_size:
            raise FileExistsError(f"Existing file differs: {final}")
        return h
    partial = dest / (source.name + ".part")
    h = hashlib.sha256()
    stored = partial.stat().st_size if partial.exists() else 0
    with source.open("rb") as src:
        if stored:
            expected = hashlib.sha256()
            with partial.open("rb") as received:
                while block := received.read(4 << 20):
                    expected.update(block)
                    h.update(src.read(len(block)))
            if expected.digest() != h.digest() or stored > source.stat().st_size:
                raise OSError(f"Invalid transfer prefix in {partial}")
        mode = "ab" if partial.exists() else "xb"
        with partial.open(mode) as out:
            while data := src.read(4 << 20):
                h.update(data)
                out.write(data)
            out.flush()
            os.fsync(out.fileno())
    if partial.stat().st_size != source.stat().st_size:
        raise OSError("Incomplete transfer")
    os.rename(partial, final)
    return h.hexdigest()


def names():
    basic = [
        "protocol.json",
        "tables.bin",
        "deep.json",
        "haar.json",
        "density_reference.json",
        "density_follow_reference.json",
        "results.json",
        "pattern_layout.bin",
        "patterns.json",
        "DEFECT_READOUTS.md",
        "activation.json",
        "boundary_control.json",
        "RECORD_MAP.png",
        "replay.json",
        "run_binaries.zip",
        "run_provenance.json",
        "geometry_source_manifest.json",
    ]
    for level in LEVELS:
        basic.extend(
            f"L{level}.{kind}"
            for kind in (
                "gates",
                "internal",
                "external",
                "internal2",
                "external2",
                "geometry.json",
                "audit.json",
                "audit2.json",
                "patterns.bin",
            )
        )
    basic.extend(f"L{level}.spot.json" for level in (6, 12, 13))
    basic.extend(f"L{level}.spot2.json" for level in (6, 12, 13))
    basic.extend(
        f"L{level}.deep.{arm}.npz"
        for level in (0, 2)
        for arm in ("native", "pinch", "blank")
    )
    basic.extend(
        f"L{level}.haar.{arm}.npz" for level in (0, 2) for arm in ("native", "pinch")
    )
    return basic


def file_identity(stat):
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]


def read_back(path):
    with path.open("rb") as stream:
        original = file_identity(os.fstat(stream.fileno()))
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
        if (
            file_identity(os.fstat(stream.fileno())) != original
            or file_identity(path.stat()) != original
        ):
            raise OSError(f"File changed during read-back: {path}")
    return dict(identity=original, sha256=checksum)


def verify_primary(folder, dest):
    result = {}
    for level in LEVELS:
        for kind in ("gates", "internal", "external", "internal2", "external2"):
            name = f"L{level}.{kind}"
            # A staging pass may have copied only the original pilot files.
            transfer(folder / name, dest)
            if level >= 12:
                print("USB read-back", name, flush=True)
            result[name] = read_back(dest / name)
    (folder / "usb-readback.json").write_text(json.dumps(result, indent=2) + "\n")


def seal(folder, dest, sim):
    files = [folder / n for n in names()] + [
        HERE / "reader.py",
        HERE / "README.md",
        bundle(folder, sim),
    ]
    manifest = dict(
        schema="oph.mamenas_visser.screen_formation.archive.v1",
        levels=list(LEVELS),
        bytes_per_cell={
            "gates": 3,
            "internal": 9,
            "external": 3,
            "internal2": 7,
            "external2": 3,
        },
        python=sys.version.split()[0],
        numpy=numpy.__version__,
        scipy=scipy.__version__,
        platform=platform.platform(),
        files={},
    )
    for file in files:
        print("archive", file.name, flush=True)
        manifest["files"][file.name] = {
            "bytes": file.stat().st_size,
            "sha256": transfer(file, dest),
        }
    manifest["payload_bytes"] = sum(m["bytes"] for m in manifest["files"].values())
    manifest["readback_verified_files"] = len(files)
    cache = folder / "usb-readback.json"
    earlier = json.loads(cache.read_text()) if cache.exists() else {}
    # An earlier read is reusable only for the identical file on this volume.
    for name, spec in manifest["files"].items():
        path = dest / name
        entry = earlier.get(name)
        if entry is None or entry["identity"] != file_identity(path.stat()):
            entry = read_back(path)
        if path.stat().st_size != spec["bytes"] or entry["sha256"] != spec["sha256"]:
            raise OSError(f"Failed read-back: {name}")
    partial = dest / "manifest.json.part"
    with partial.open("x") as f:
        f.write(json.dumps(manifest, indent=2) + "\n")
        f.flush()
        os.fsync(f.fileno())
    os.rename(partial, dest / "manifest.json")
    print("verified", len(files), manifest["payload_bytes"], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--sim", type=Path, required=True)
    ap.add_argument("--verify-primary", action="store_true")
    a = ap.parse_args()
    if a.verify_primary:
        verify_primary(a.folder, a.dest)
    else:
        seal(a.folder, a.dest, a.sim)
