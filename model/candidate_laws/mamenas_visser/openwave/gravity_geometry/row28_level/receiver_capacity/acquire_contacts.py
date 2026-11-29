"""Read two observers' reciprocal records and label the transmission cut."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import struct
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.experiments.mamenas_visser_formation.geometry import neighbors

ARCHIVE = Path(
    os.getenv(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)
LEVELS = (0, 1, 2, 6)
MANIFEST = "cf40777c39d08427a7d95b4b0033ec01a0f389860b6d8d13dd38b34235811061"


def read(file, digest):
    data = file.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Source hash differs at {file.name}")
    return data


def acquire():
    manifest = json.loads(read(ARCHIVE / "manifest.json", MANIFEST))["files"]
    cfg = json.loads(
        read(ARCHIVE / "protocol.json", manifest["protocol.json"]["sha256"])
    )
    roots = (
        np.asarray(cfg["root_neighbor"], dtype=np.int32),
        np.asarray(cfg["root_reciprocal_slot"], dtype=np.uint8),
    )
    chunks, custody = [], {"archive_manifest": MANIFEST, "files": {}, "surveys": []}
    for level in LEVELS:
        size = 20 * 4**level
        data = {}
        for field, width in (
            ("internal", 9),
            ("gates", 3),
            ("external", 3),
            ("external2", 3),
        ):
            name = f"L{level}.{field}"
            raw = read(ARCHIVE / name, manifest[name]["sha256"])
            data[field] = np.frombuffer(raw, dtype=np.uint8).reshape(size, width)
            custody["files"][name] = manifest[name]
        adj, back = neighbors(roots, level, 0, size)
        gate = data["gates"]
        own, other = gate & 15, gate >> 4
        if np.any(own >= 12) or np.any(
            np.diff(np.sort(own, axis=1).astype(int), axis=1) == 0
        ):
            raise ValueError("Each face must expose three different physical ports")
        if not np.array_equal(own[adj, back], other):
            raise ValueError("Port heralds are not reciprocal")
        faces = np.arange(size)[:, None]
        slots = np.arange(3)
        if not np.all(adj[adj, back] == faces) or not np.all(back[adj, back] == slots):
            raise ValueError("The two endpoints do not agree on the external contact")
        for field in ("external", "external2"):
            marks = data[field] & 15
            if not np.array_equal(marks[adj, back], marks):
                raise ValueError("Observers give different comparison signs")
        words = data["internal"][:, 0].astype(np.uint16) + 256 * data["internal"][
            :, 1
        ].astype(np.uint16)
        sectors = (words[:, None] >> own) & 1
        i, j = np.nonzero(faces < adj)
        peer = adj[i, j]
        opaque = np.random.default_rng(8736101).permutation(size)
        records = np.empty(len(i), dtype=[("a", "<u4"), ("b", "<u4"), ("bits", "u1")])
        records["a"], records["b"] = opaque[i], opaque[peer]
        records["bits"] = sectors[i, j] + 2 * sectors[peer, back[i, j]]
        chunks.extend((struct.pack("<II", size, len(i)), records.tobytes()))
        custody["surveys"].append(
            {
                "level": level,
                "cells": size,
                "reciprocal_gates": len(i),
                "compared_signs": 8 * len(i),
            }
        )
    raw = b"".join(chunks)
    custody["raw_sha256"] = hashlib.sha256(raw).hexdigest()
    custody["design_sha256"] = hashlib.sha256(
        (HERE / "DESIGN.md").read_bytes()
    ).hexdigest()
    return raw, custody


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    opts = cli.parse_args()
    raw, custody = acquire()
    archive, source = HERE / "contacts.bin.gz", HERE / "formation-source.json"
    if opts.write and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    if opts.write and not source.exists():
        source.write_text(json.dumps(custody, indent=2) + "\n")
    if raw != gzip.decompress(archive.read_bytes()) or custody != json.loads(
        source.read_bytes()
    ):
        raise ValueError("Fresh formation readout differs")
    print(
        "Verified reciprocal identifiers, heralds and both sign words on four entire boards."
    )
