"""Produce a portable v5 worker and an explicit inventory of preparation inputs."""

import argparse
import gzip
import json
import tarfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
BASE = V5.parent / "reciprocal_seam"
V4RECEIPTS = V5.parent / "reciprocal_seam_v4/openwave/slice202/receipts"
PINS = {
    "level8": "49f2d2369357562fcd319ada829a6a6359d554bf5776dfe862eb5e21a02c620c",
    "level10": "9ef87335ae87a89a657ff5968084293adcce286be23128a61aa5f8033f536028",
    "level202-r13952": "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07",
}
RELEASE = "20261216-recorded-seam-v5"
LAYOUT = ("neighbors.u32", "reverse.u8", "ports.u8")


def hashed(b):
    return sha256(b).hexdigest()


def build(ldc, dest):
    stock = json.loads((V5 / "preparations.json").read_bytes())
    names = {
        p.name: p.read_bytes()
        for p in (
            HERE / "worker.py",
            V4RECEIPTS.parent / "peers.cpp",
            V4RECEIPTS.parent / "peers.py",
            HERE / "journal_all.cpp",
            BASE / "level202_observer.cpp",
            BASE / "cloud" / "electric_storage.py",
            BASE / "coupled" / "tables.bin.gz",
            *(
                ldc / "science" / "reciprocal_seam_v5" / name
                for name in ("primary.cpp", "catalogue.cpp")
            ),
        )
    }
    for x in ["coupled_run.cpp", "boundary_closure.hpp"]:
        names["coupled/" + x] = (BASE / "coupled" / x).read_bytes()
    prep = {}
    for k in range(1, 5):
        ref = stock["levels"][str(k)]
        path = BASE / "runs" / f"level{k}-seed2026120113.npz"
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
    for name, pin in PINS.items():
        data = (V4RECEIPTS / name / "manifest.json").read_bytes()
        assert hashed(data) == pin
        doc = json.loads(data)
        cols = list(LAYOUT)
        large = name.startswith("level202")
        if large:
            cols += ["keys.u64", "core-mask.u8", "geometry.json", "boundary.json"]
            raw = json.loads((V4RECEIPTS / name / "level202-central.json").read_text())[
                "raw_origin_rows_sha256"
            ]
        else:
            raw = doc["raw_origin_rows_sha256"]
        prep[name] = {
            "level": 202 if large else doc["level"],
            "owners": 296040529 if large else doc["owners"],
            "seed": 2026120202 if large else 2026120113,
            "reference_manifest_sha256": pin,
            "wiring_run": doc["job"],
            "wiring": {f: doc["files"][f"{name}/material/{f}"] for f in cols},
            "raw_origin_rows_sha256": raw,
        }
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
