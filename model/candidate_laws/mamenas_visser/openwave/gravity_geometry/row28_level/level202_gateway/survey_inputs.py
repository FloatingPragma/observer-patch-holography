"""Acquire the original angular geometry, local USB gateway receipts and immutable source pins."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RER = HERE.parents[6]
SIM = RER.parent / "oph-model-sim/oph_model_sim"
USB = Path("/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129")
sys.path.insert(0, str(HERE))
from source_rules import arrays, reference, PREFIX  # noqa: E402

sys.path.insert(0, str(RER))
from model.experiments.mamenas_visser_formation.reader import peer  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make(folder):
    samples = json.loads((HERE / "addresses.json").read_bytes())
    chosen = [
        divmod(int(row["v"]), 3) for row in samples["draws"] if row["v"] is not None
    ]
    n = 4**202
    chosen.extend((x, s) for x in (n - 1, 0) for s in range(3))
    cfg = json.loads((folder / "protocol.json").read_bytes())
    db = json.loads((folder / "manifest.json").read_bytes())["files"]
    records = {}
    sums = {}
    for level in (0, 1, 2, 6, 12, 13):
        name = f"L{level}.gates"
        marks = {}
        sums[name] = db[name]
        path = folder / name
        if path.stat().st_size != db[name]["bytes"]:
            raise ValueError("truncated source labels")
        with path.open("rb") as f:
            for address, s in chosen:
                prefix = address >> (2 * (202 - level))
                other, slot = peer(cfg, level, prefix, s)
                for k in (prefix, other):
                    f.seek(3 * k)
                    obs = list(f.read(3))
                    assert len(obs) == 3
                    marks[str(k)] = obs
                a = marks[str(prefix)][s]
                b = marks[str(other)][slot]
                assert a % 16 == b // 16 and a // 16 == b % 16
        records[str(level)] = marks
    a, b = candidate.port_vectors()
    antipodal = [
        next(i for i in range(12) if (a[i] == -v).all() and (b[i] == -u).all())
        for v, u in zip(a, b)
    ]
    pins = [
        RER / "model/experiments/mamenas_visser_formation/geometry.py",
        RER / "model/experiments/mamenas_visser_formation/reader.py",
        RER / "model/candidate_laws/mamenas_visser/candidate.py",
    ]
    angular = {}
    for name in ("boards.py", "bigboard.py"):
        angular[PREFIX + name] = digest(reference(name))
        if (SIM / name).is_file() and digest(SIM / name) != angular[PREFIX + name]:
            raise ValueError(
                "The live angular geometry differs from its captured source"
            )
    return {
        "geometric_literals": arrays(),
        "root_neighbors": cfg["root_neighbor"],
        "root_reverse_slots": cfg["root_reciprocal_slot"],
        "native_generator_antipodes": antipodal,
        "archived_endpoint_bytes": records,
        "archive_file_receipts": sums,
        "source_sha256": {
            **angular,
            **{str(p.relative_to(RER.parent)): digest(p) for p in pins},
        },
        "protocol_sha256": digest(folder / "protocol.json"),
        "archive_manifest_sha256": digest(folder / "manifest.json"),
        "address_ledger_sha256": digest(HERE / "addresses.json"),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--archive", type=Path, default=USB)
    a = p.parse_args()
    dest = HERE / "inputs.json"
    out = json.dumps(make(a.archive), sort_keys=True, separators=(",", ":")) + "\n"
    if a.write:
        dest.write_text(out)
    elif dest.read_text() != out:
        raise ValueError("Source survey changed")
    print("Reciprocal USB bytes and candidate geometry", digest(dest))
