"""Recount all ordered gateway-label triples on every released formation sphere."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT = Path("/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129")
DESIGN = "f0e9dd5c62309c41a5055f0a65be09fe416d48a3abeca93f28f9e320d3865041"


def make(folder):
    if hashlib.sha256((HERE / "REFINEMENT.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Refinement statistic changed")
    manifest = (folder / "manifest.json").read_bytes()
    files = json.loads(manifest)["files"]
    output = {}
    for level in (0, 1, 2, 6, 12, 13):
        name = f"L{level}.gates"
        expected = files[name]
        total = 0
        counts = Counter()
        digest = hashlib.sha256()
        with (folder / name).open("rb") as fd:
            while block := fd.read(3 * 2**20):
                digest.update(block)
                cells = np.frombuffer(block, np.uint8).reshape(-1, 3).astype(np.uint32)
                key = cells[:, 0] + (cells[:, 1] << 8) + (cells[:, 2] << 16)
                values, freq = np.unique(key, return_counts=True)
                counts.update(dict(zip(map(int, values), map(int, freq), strict=True)))
                total += len(block)
        if (
            total != expected["bytes"]
            or digest.hexdigest() != expected["sha256"]
            or sum(counts.values()) != 20 * 4**level
        ):
            raise ValueError(f"Archive hash or enrollment at level {level}")
        output[name] = {
            "level": level,
            "actual_bytes": total,
            "archive_sha256": digest.hexdigest(),
            "triples": [[k, v] for k, v in sorted(counts.items())],
        }
        print(name, total, "bytes", len(counts), "ordered triple classes", flush=True)
    return {
        "design_sha256": DESIGN,
        "manifest_sha256": hashlib.sha256(manifest).hexdigest(),
        "files": output,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=DEFAULT)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    out = make(a.archive)
    dest = HERE / "refinement-counts.json"
    if a.write:
        dest.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    elif json.loads(dest.read_bytes()) != out:
        raise ValueError("Archived gate survey changed")
