"""Collect six native outlet books for each enrolled ordinary v0.1 exposure."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "four_body_field"))
from books import prepare_witness, read_exposure, readers, settle

PARTS = {
    "calibration": (1901, (0, 1, 2)),
    "held-reference": (1879, (0, 1)),
    "held-double": (1879, (2,)),
}
BASES = {"L": [0, 0, 1], "R": [0, 1, 1]}


def acquire(part):
    seed, doses = PARTS[part]
    if part == "held-double":
        forecast = json.loads((HERE / "forecast.json").read_bytes())
        for name, digest in forecast["inputSHA256"].items():
            assert sha256((HERE / name).read_bytes()).hexdigest() == digest
    opening, _ = prepare_witness(seed)
    outlets, sides = readers(opening)
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    old = {
        (r["background"], r["dose"]): r["collectors"]
        for r in previous["arms"]
        if r["seed"] == seed
    }
    assert list(opening.a.active.nonzero()[0]) == list(range(38))
    prepared = []
    for label, base in BASES.items():
        for dose in doses:
            for donor in range(38) if dose else [None]:
                trial = settle(opening, base + [donor] * dose)
                counts, book = read_exposure(opening, trial, outlets, sides, keep=True)
                assert sum(counts) == 3 + dose
                if donor is None or donor == 8:
                    assert old[label, dose] == book
                prepared.append(
                    dict(background=label, donor=donor, dose=dose, collectors=book)
                )
    return dict(
        seed=seed,
        bases=BASES,
        planSHA256=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        arms=prepared,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("part", choices=PARTS)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    value = acquire(opts.part)
    raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / (opts.part + ".json.gz")
    if opts.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(p.read_bytes())
    print(opts.part, len(value["arms"]), "cleared exposures")
