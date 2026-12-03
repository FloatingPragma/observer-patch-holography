"""Verify the same-address radius-256 material comparison from the two public releases.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
import hashlib
import json
from pathlib import Path
import struct
import zlib

import numpy as np


V3 = Path(__file__).resolve().parents[2]
CENTER, RADIUS = 1_048_575, 256
BASE = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"
SMALL = BASE + "20261201-versioned-v3/observations/supplementary/level10/material/"
LARGE = BASE + "20261201-coupled-v2/level13/"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_file(path, expected):
    with path.open("rb") as source:
        require(hashlib.file_digest(source, "sha256").hexdigest() == expected, f"Wrong digest for {path.name}")


def read_shard(path, entry):
    verify_file(path, entry["sha256"])
    data = path.read_bytes()
    header = struct.Struct("<8sHHHII")
    magic, width, science, packed, frame, count = header.unpack_from(data)
    dtype = np.dtype([("address", ">u4"), ("neighbors", ">u4", (3,)),
                      ("ports", "u1", (6,)), ("material", "u1", (48,))])
    require((magic, width, science, packed, frame, count) ==
            (b"JLAWFRM1", 4, 48, dtype.itemsize, entry["frame_rows"], entry["count"]), "Unexpected shard layout")
    blocks = (count + frame - 1) // frame
    offsets = [struct.unpack_from("<I", data, header.size + 8*i + 4)[0] for i in range(blocks)]
    offsets.append(struct.unpack_from("<I", data, header.size + 8*blocks)[0])
    require(offsets[-1] == len(data), "Frame index does not cover the shard")
    raw = b"".join(zlib.decompress(data[a:b]) for a, b in zip(offsets, offsets[1:]))
    records = np.frombuffer(raw, dtype=dtype)
    require(np.array_equal(records["address"], np.arange(count)), "Shard addresses do not equal their row indices")
    return records["neighbors"], records["material"]


def disk(graph):
    seen = np.zeros(len(graph), dtype=bool)
    frontier = np.array([CENTER])
    seen[frontier] = True
    for _ in range(RADIUS):
        candidates = np.unique(graph[frontier])
        require(candidates.max() < len(graph), "Disk crosses the supplied archive boundary")
        frontier = candidates[~seen[candidates]]
        seen[frontier] = True
    return np.flatnonzero(seen)


def compare(small, manifest_path, shard_path, identity_path):
    small_run = json.loads(archived_run_path("level10-all-observers-prefix.json").read_text())
    identity = json.loads(identity_path.read_text())
    verify_file(manifest_path, identity["archived_manifest_sha256"])
    manifest = json.loads(manifest_path.read_bytes())
    require(identity["passed"] and identity["owners_compared_exhaustively"] == 20*4**13 and
            small_run["seed"] == identity["seed"] == manifest["provenance"]["seed"], "Unmatched v3 preparations")
    input_hashes = {name: small_run["base_input_sha256"][name] for name in ("neighbors.u32", "rows.u8")}
    for name, expected in input_hashes.items():
        verify_file(small/name, expected)
    n = small_run["owners"]
    g10 = np.memmap(small/"neighbors.u32", dtype="<u4", mode="r", shape=(n,3))
    rows10 = np.memmap(small/"rows.u8", dtype="u1", mode="r", shape=(n,48))
    entry = manifest["shards"][0]
    g13, rows13 = read_shard(shard_path, entry)
    ids = disk(g10)
    require(len(ids) == 98_689 and np.array_equal(ids, disk(g13)), "Different disk membership")
    peers, material = g10[ids], rows10[ids]
    require(np.array_equal(peers, g13[ids]), "Different ordered native neighbors")
    require(np.array_equal(material, rows13[ids]), "Different native material records")
    hashes = {label: hashlib.sha256(array.tobytes()).hexdigest() for label, array in
              (("sorted_native_addresses_le_u32", ids.astype("<u4")),
               ("ordered_neighbors_le_u32", peers), ("material_rows_u8", material))}
    return {
        "release": small_run["release"], "levels": [10,13], "shared_seed": small_run["seed"],
        "center_native_address": CENTER, "radius_native_hops": RADIUS,
        "selection": "Level 13 census disk centered geometrically in shard zero. On Level 10 use the same numeric address. Compute disk masks independently by native graph distance.",
        "compared_owners": len(ids), "ordered_neighbors_per_owner": 3, "material_bytes_per_owner": 48,
        "membership_mismatches": 0, "ordered_neighbor_mismatches": 0, "material_byte_mismatches": 0,
        "shared_sha256": hashes,
        "inputs": {"level10": {name: {"url": SMALL+name, "sha256": digest} for name, digest in input_hashes.items()},
                   "level13_manifest": {"url": LARGE+"manifest.json", "sha256": identity["archived_manifest_sha256"]},
                   "level13_shard": {"url": LARGE+entry["path"], "sha256": entry["sha256"]},
                   "level13_v3_material_identity": BASE+"20261201-versioned-v3/observations/level13-material-identity.json"},
        "reproduce": "Place the two Level 10 inputs in LEVEL10_DIR. Run python3 matched_material_disk.py LEVEL10_DIR MANIFEST_JSON SHARD_JLH. If the v3 identity receipt is absent locally, download it from the listed URL and pass --level13-identity FILE.",
        "scope": "One shared-seed addressed interior and its 48-byte native material records. Versioned histories, temperatures, particle masses and abundance across seeds require separate comparisons."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("level10_dir", "level13_manifest", "level13_shard"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--level13-identity", type=Path,
                        default=V3.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json",
                        help="v3 certificate for the public Level 13 material archive")
    args = parser.parse_args()
    receipt = compare(args.level10_dir, args.level13_manifest, args.level13_shard,
                      args.level13_identity)
    registered = json.loads(Path(__file__).with_name("matched-material-disk.json").read_text())
    require(receipt == registered, "Recomputed disk differs from the registered receipt")
    print(json.dumps(receipt, indent=2))
