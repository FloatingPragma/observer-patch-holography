"""Produce a portable worker and an explicit inventory of preparation inputs."""

import argparse
import gzip
import json
import tarfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parent
# Wiring too large for this repository. The inventory binds lengths and digests of its files.
STAGED = ("level8", "level10", "level202-r13952")
RELEASE = "20261216-recorded-seam-v5"
LAYOUT = ("neighbors.u32", "reverse.u8", "ports.u8")


def hashed(b):
    return sha256(b).hexdigest()


def build(ldc, dest):
    stock = json.loads((LAW / "preparations.json").read_bytes())
    names = {
        p.name: p.read_bytes()
        for p in (
            HERE / "worker.py",
            HERE / "peers.cpp",
            HERE / "peers.py",
            HERE / "journal_all.cpp",
            HERE / "level202_observer.cpp",
            HERE / "electric_storage.py",
            LAW / "base" / "tables" / "tables.bin.gz",
            *(
                ldc / "science" / "reciprocal_seam_v5" / name
                for name in ("primary.cpp", "catalogue.cpp")
            ),
        )
    }
    for x in ["coupled_run.cpp", "boundary_closure.hpp"]:
        names["coupled/" + x] = (HERE / "coupled" / x).read_bytes()
    prep = {}
    for k in range(1, 5):
        ref = stock["levels"][str(k)]
        path = LAW / "base" / "runs" / f"level{k}-seed2026120113.npz"
        assert hashed(path.read_bytes()) == ref["archive"]
        name = f"level{k}"
        with np.load(path, allow_pickle=False) as f:
            assert f["level"] == k and f["seed"] == 2026120113
            keys = {}
            for attr, fn in zip(
                ("neighbors", "reverse", "mouths"), LAYOUT, strict=True
            ):
                b = f[attr].tobytes()
                names[f"wiring/{name}/{fn}"] = b
                keys[fn] = {"bytes": len(b), "sha256": hashed(b)}
            prep[name] = {
                "level": k,
                "owners": 20 * 4**k,
                "seed": 2026120113,
                "wiring": keys,
                "reference_manifest_sha256": ref["manifest"],
                "archive_sha256": ref["archive"],
                "first_receipts_raw_sha256": hashed(f["first_receipts"].tobytes()),
            }
    staged = json.loads((HERE / "receipts" / "inputs.json").read_bytes())["preparation"]
    prep |= {name: staged[name] for name in STAGED}
    source = {
        k: hashed(v) for k, v in sorted(names.items()) if not k.startswith("wiring/")
    }
    spec = {
        "law": "reciprocal_seam_v5",
        "release": RELEASE,
        "preparation": prep,
        "sources": source,
    }
    names["inputs.json"] = (json.dumps(spec, indent=2, sort_keys=True) + "\n").encode()
    with (
        dest.open("wb") as file,
        gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0) as z,
        tarfile.open(fileobj=z, mode="w|") as archive,
    ):
        for key, b in sorted(names.items()):
            info = tarfile.TarInfo(key)
            info.size = len(b)
            archive.addfile(info, BytesIO(b))
    return hashed(dest.read_bytes()), spec


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    parser.add_argument(
        "--ldc", type=Path, default=HERE.parents[4] / "large-defect-collider"
    )
    a = parser.parse_args()
    digest, meta = build(a.ldc, a.destination)
    print(digest, meta["sources"]["primary.cpp"])
