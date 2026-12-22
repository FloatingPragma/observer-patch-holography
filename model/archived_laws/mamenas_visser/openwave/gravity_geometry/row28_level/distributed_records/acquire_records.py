"""Acquire paired gateway tag/mark words and two independent isotropic comparison laboratories."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "receiver_capacity"))
import acquire_contacts as contact  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402

DTYPE = [("left", "<u4"), ("right", "<u4"), ("heralds", "u1"), ("signs", "u1")]
SEEDS = (281413, 281429)
LENGTHS = (1, 4, 8, 16, 32, 64)
TRIALS = 32768


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def boards():
    pinned = json.loads(
        (HERE.parent / "receiver_capacity/formation-source.json").read_bytes()
    )
    manifest = json.loads(
        contact.read(contact.ARCHIVE / "manifest.json", pinned["archive_manifest"])
    )["files"]
    choices = json.loads(
        contact.read(
            contact.ARCHIVE / "protocol.json", manifest["protocol.json"]["sha256"]
        )
    )
    root = (
        np.array(choices["root_neighbor"], np.int32),
        np.array(choices["root_reciprocal_slot"], np.uint8),
    )
    pieces, original, inputs = [], [], {}
    for level in contact.LEVELS:
        n = 20 * 4**level
        adj, back = contact.neighbors(root, level, 0, n)
        data = {}
        for field, width in (
            ("internal", 9),
            ("gates", 3),
            ("external", 3),
            ("external2", 3),
        ):
            member = f"L{level}.{field}"
            raw = contact.read(contact.ARCHIVE / member, manifest[member]["sha256"])
            inputs[member] = digest(raw)
            data[field] = np.frombuffer(raw, dtype="u1").reshape(n, width)
        face = np.arange(n)[:, None]
        if not np.all(adj[adj, back] == face) or not np.all(
            back[adj, back] == np.arange(3)
        ):
            raise ValueError("Nonreciprocal physical interface")
        port = data["gates"] & 15
        if not np.array_equal(port[adj, back], data["gates"] >> 4):
            raise ValueError("External observers disagree on their port names")
        if np.any(port >= 12) or np.any(np.diff(np.sort(port, axis=1), axis=1) == 0):
            raise ValueError("The three physical port addresses must be distinct")
        words = data["internal"][:, 0].astype(np.uint16) + 256 * data["internal"][
            :, 1
        ].astype(np.uint16)
        tags = (words[:, None] >> port) & 1
        marks = (data["external"] & 15) | ((data["external2"] & 15) << 4)
        if not np.array_equal(marks[adj, back], marks):
            raise ValueError("Endpoints do not share the same eight-sign word")
        i, j = np.nonzero(face < adj)
        peer = adj[i, j]
        opaque = np.random.default_rng(8736101).permutation(n)
        rec = np.empty(len(i), dtype=DTYPE)
        rec["left"], rec["right"] = opaque[i], opaque[peer]
        rec["heralds"] = tags[i, j] + 2 * tags[peer, back[i, j]]
        rec["signs"] = marks[i, j]
        head = struct.pack("<II", n, len(i))
        pieces.extend((head, rec.tobytes()))
        original.extend(
            (
                head,
                np.frombuffer(rec.tobytes(), dtype="u1")
                .reshape(-1, 10)[:, :9]
                .tobytes(),
            )
        )
    if digest(b"".join(original)) != pinned["raw_sha256"]:
        raise ValueError(
            "Contact identities or heralds differ from the original publication"
        )
    return b"".join(pieces), inputs


def laboratory():
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    minus = (eye - swap) / 2
    stocks = [p / 3 for p in candidate.SECTORS]
    probs = [
        candidate.probability(np.kron(stocks[0], stock), minus) for stock in stocks
    ]
    other = [
        candidate.probability(np.kron(stocks[1], stock), minus)
        for stock in reversed(stocks)
    ]
    if not np.allclose(probs, other, atol=1e-14):
        raise ValueError("Clock-sector exchange changes the sign instrument")
    quietness = 0.0
    for edge in candidate.LABELLING:
        for s in (0.0, 0.23, 1.0, np.sqrt(2.0)):
            operators = candidate.seam_kraus(edge, s)
            for stock in stocks:
                quietness = max(
                    quietness,
                    float(np.max(np.abs(candidate.channel(operators, stock) - stock))),
                )
    results = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        items = {}
        for k in LENGTHS:
            methods = {"fresh": [], "repeated_first": []}
            for p in probs:
                draws = rng.random((TRIALS, k)) < p
                for name, counts in (
                    ("fresh", draws.sum(axis=1)),
                    ("repeated_first", k * draws[:, 0]),
                ):
                    methods[name].append(np.bincount(counts, minlength=k + 1).tolist())
            items[str(k)] = methods
        results[str(seed)] = items
    return {
        "native_negative_probabilities": np.round(probs, 14).tolist(),
        "largest_isotropic_stock_change": round(quietness, 14),
        "trials_per_conditional_arm": TRIALS,
        "comparisons": results,
        "candidate_sha256": digest(Path(candidate.__file__).read_bytes()),
    }


def compare(path, raw, write, zipped=False):
    if write and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0) if zipped else raw)
    actual = path.read_bytes()
    if (gzip.decompress(actual) if zipped else actual) != raw:
        raise ValueError(f"Regeneration changed {path.name}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    raw, inputs = boards()
    compare(HERE / "gate-records.bin.gz", raw, args.write, True)
    record = {
        "design_sha256": digest((HERE / "DESIGN.md").read_bytes()),
        "inputs": inputs,
        "uncompressed_gate_sha256": digest(raw),
        "laboratories": laboratory(),
    }
    compare(
        HERE / "measurements.json",
        (json.dumps(record, indent=2) + "\n").encode(),
        args.write,
    )
    print(
        "Matched reciprocal tag and sign records and two native treatment/control laboratories."
    )
