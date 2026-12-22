"""Price the complete sign record at physically quiet seams over every released sphere."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from acquire_clock import candidate, formation
from clock_readings import exact

HERE = Path(__file__).resolve().parent


def quiet_pairs():
    generators = candidate.generators(*candidate.port_vectors())
    silent = []
    for i, a in enumerate(generators):
        for j, b in enumerate(generators):
            terms = candidate.seam_terms(a, b)
            if all(np.count_nonzero(t) == 0 for t in terms):
                if not np.array_equal(a, -b):
                    raise ValueError("Silent source is not the antipodal generator")
                silent.append((i, j))
    return silent


def acquire():
    pairs = quiet_pairs()
    root = formation.ARCHIVE
    catalog = json.loads(formation.read(root / "manifest.json", formation.MANIFEST))[
        "files"
    ]
    levels = sorted(
        int(s.removeprefix("L").removesuffix(".gates"))
        for s in catalog
        if s.startswith("L") and s.endswith(".gates")
    )
    if levels != [0, 1, 2, 6, 12, 13]:
        raise ValueError("Changed set of released complete gate files")
    silent_word = exact(0.0, 256)[1]
    report = {}
    for lev in levels:
        name = f"L{lev}.gates"
        digest = sha256()
        counts = np.zeros(256, dtype=np.int64)
        with (root / name).open("rb") as file:
            while chunk := file.read(8 << 20):
                digest.update(chunk)
                counts += np.bincount(
                    np.frombuffer(chunk, dtype=np.uint8), minlength=256
                )
        if digest.hexdigest() != catalog[name]["sha256"]:
            raise ValueError("Different archived gateway file " + name)
        ordered = counts.reshape(16, 16)
        if (
            not np.array_equal(ordered, ordered.T)
            or ordered[12:, :].any()
            or ordered[:, 12:].any()
        ):
            raise ValueError("Reciprocal direction counts failed")
        if any(ordered[i, i] % 2 for i in range(12)) or counts.sum() != 60 * 4**lev:
            raise ValueError("Missing or duplicated triangle ports")
        total = int(counts.sum() // 2)
        n = sum(int(ordered[i, j]) for i, j in pairs) // 2
        report[str(lev)] = {
            "sha256": digest.hexdigest(),
            "bytes": int(counts.sum()),
            "gateways": total,
            "silent": n,
            "complete_record_floor": 1.5 * n / total * silent_word,
        }
    return {
        "design_sha256": sha256((HERE / "READOUT_BOUND.md").read_bytes()).hexdigest(),
        "ordered_quiet_port_pairs": pairs,
        "silent_word_information": silent_word,
        "screens": report,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    value = json.loads(json.dumps(acquire()))
    p = HERE / "quiet-gates.json"
    if args.write and not p.exists():
        p.write_text(json.dumps(value, indent=2) + "\n")
    if json.loads(p.read_bytes()) != value:
        raise ValueError("Different physical decomposition or source census")
    print(
        "Verified the zero generators, directions, and complete-record lower bound on all six archived spheres."
    )
