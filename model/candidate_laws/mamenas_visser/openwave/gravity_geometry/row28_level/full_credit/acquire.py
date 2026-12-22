"""Project the two-sided contact observations from the registered formation USB."""

import argparse
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

from measure import HELD, HERE, SMALL, require, straight_chain

RER = HERE.parents[6]
sys.path.insert(0, str(RER))
from model.experiments.mamenas_visser_formation.geometry import neighbors  # noqa: E402
from model.experiments.mamenas_visser_formation.reader import peer  # noqa: E402

ARCHIVE = Path(
    os.environ.get(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_sources(level, manifest, full_hash):
    cells = 20 * 4**level
    arrays, stamps = {}, {}
    for kind, width in (
        ("internal", 9),
        ("gates", 3),
        ("external", 3),
        ("external2", 3),
    ):
        path = ARCHIVE / f"L{level}.{kind}"
        given = manifest["files"][path.name]
        require(
            path.stat().st_size == given["bytes"] == cells * width,
            f"Wrong size of {path}",
        )
        if full_hash or level in SMALL:
            require(file_hash(path) == given["sha256"], f"Content changed at {path}")
        stamps[path.name] = given
        arrays[kind] = np.memmap(path, "uint8", mode="r", shape=(cells, width))
    return arrays, stamps


def stars(level, raw):
    total = 5 * 4**level
    if level in SMALL:
        parents = np.arange(total)
        starts = [0]
    else:
        width = total // 80
        starts = []
        for stratum in range(80):
            label = f"MV-OW28-horizon-stars/{level}/{stratum}".encode("ascii")
            pick = int.from_bytes(hashlib.sha256(label).digest(), "big")
            starts.append(stratum * width + 128 * (pick % (width // 128)))
        parents = (np.array(starts)[:, None] + np.arange(128)).ravel()
    central = (4 * parents + 3)[:, None]
    slots = np.arange(3)
    siblings = 4 * parents[:, None] + (slots + 1) % 3
    unique, inv = np.unique(
        np.concatenate((central, siblings), axis=1), return_inverse=True
    )
    positions = inv.reshape(len(parents), 4)
    secbytes = raw["internal"][unique, :2].astype(np.uint16)
    words = secbytes[:, 0] + 256 * secbytes[:, 1]
    values = [
        np.broadcast_to(words[positions[:, :1]], siblings.shape),
        words[positions[:, 1:]],
    ]
    for key in ("gates", "external", "external2"):
        rows = raw[key][unique]
        own, other = rows[positions[:, :1], slots], rows[positions[:, 1:], 1]
        if key != "gates":
            own, other = own % 16, other % 16
        values.extend([own, other])
    return np.stack(values, axis=-1).astype("<u2"), starts


def contacts(cfg, level, raw):
    size = raw["gates"].shape[0]
    if level in SMALL:
        keys = np.arange(size, dtype=np.int32)
        root = (
            np.array(cfg["root_neighbor"], np.int32),
            np.array(cfg["root_reciprocal_slot"], np.uint8),
        )
        adj, back = neighbors(root, level, 0, size)
    else:
        used = {}

        @lru_cache(None)
        def cross(face, slot):
            other = peer(cfg, level, face, slot)
            used[face, slot] = other
            used[other] = face, slot
            return other

        straight_chain((0, 0), cross)
        keys = np.array(sorted({face for face, _ in used}), dtype=np.int32)
        at = {int(key): i for i, key in enumerate(keys)}
        adj = np.full((len(keys), 3), -1, np.int32)
        back = np.full((len(keys), 3), -1, np.int8)
        for (f, j), (v, k) in used.items():
            adj[at[f], j], back[at[f], j] = at[v], k
    # An observer can match identities. The decoder receives no hierarchical address.
    order = np.random.default_rng(476779).permutation(len(keys))
    rename = np.argsort(order)
    relabelled = np.where(adj >= 0, rename[adj], -1)
    result = {
        "adj": relabelled[order].astype("<i4"),
        "back": back[order].astype("i1"),
        "seed": np.array([rename[0], 0], "<i4"),
    }
    for name, kind in (
        ("gate", "gates"),
        ("first", "external"),
        ("second", "external2"),
    ):
        values = raw[kind][keys]
        if name != "gate":
            values = values % 16
        result[name] = values[order].copy()
    return result


def run(destination, full_hash):
    manifest_path = ARCHIVE / "manifest.json"
    manifest_hash = file_hash(manifest_path)
    known = json.loads((HERE.parents[1] / "inputs.json").read_bytes())
    require(manifest_hash == known["archive_manifest_sha256"], "Unknown USB archive")
    manifest = json.loads(manifest_path.read_bytes())
    protocol_path = ARCHIVE / "protocol.json"
    require(
        file_hash(protocol_path) == manifest["files"]["protocol.json"]["sha256"],
        "Unrecognized protocol",
    )
    cfg = json.loads(protocol_path.read_bytes())
    items, sources, windows = {}, {}, {}
    for level in (*SMALL, *HELD):
        raw, stamps = load_sources(level, manifest, full_hash)
        observed = contacts(cfg, level, raw)
        if level:
            observed["stars"], windows[str(level)] = stars(level, raw)
        for name, values in observed.items():
            items[f"L{level}_{name}"] = values
        sources.update(stamps)
        print(f"Paired contact projection finished on level {level}.", flush=True)
    np.savez_compressed(destination / "contacts.npz", **items)
    custody = {
        "archive_directory": ARCHIVE.name,
        "archive_manifest_sha256": manifest_hash,
        "protocol_sha256": file_hash(protocol_path),
        "declared_source_files": sources,
        "small_files_rehashed_in_full": True,
        "deep_access": "size and pinned manifest, projected spans",
        "sample_block_parent_start": windows,
        "array_sha256": {
            k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in items.items()
        },
        "design_sha256": file_hash(HERE / "DESIGN.md"),
    }
    (destination / "custody.json").write_text(json.dumps(custody, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="save the first extraction"
    )
    parser.add_argument(
        "--hash-all",
        action="store_true",
        help="additionally read every byte of all deep source files",
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        run(work, args.hash_all)
        if args.write:
            for file in ("contacts.npz", "custody.json"):
                with (HERE / file).open("xb") as stream:
                    stream.write((work / file).read_bytes())
        else:
            require(
                json.loads((HERE / "custody.json").read_bytes())
                == json.loads((work / "custody.json").read_bytes()),
                "Fresh source projection differs",
            )
            with (
                np.load(HERE / "contacts.npz") as expected,
                np.load(work / "contacts.npz") as got,
            ):
                require(
                    expected.files == got.files
                    and all(np.array_equal(expected[k], got[k]) for k in got.files),
                    "Portable arrays differ from the fresh USB records",
                )
            if args.hash_all:
                sources = json.loads((work / "custody.json").read_bytes())[
                    "declared_source_files"
                ]
                scanned = sum(item["bytes"] for item in sources.values())
                print(
                    f"Matched SHA-256 of all {len(sources)} source files ({scanned} bytes) and every projected array."
                )
