"""Run both backgrounds and all three source doses on fresh ordinary v0.1 banks."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "four_body_field")]
from books import prepare_witness, read_exposure, readers, settle, working_books


def collect():
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    output = []
    for seed in (1901, 1879):
        parent, _ = prepare_witness(seed)
        archive = next(r for r in previous if r["seed"] == seed)
        outlets, sides = readers(parent)
        for name, base in (("L", [0, 0, 1]), ("R", [0, 1, 1])):
            old = next(r for r in archive["references"] if r["base"] == base)
            for dose in (0, 1, 2):
                trial = settle(parent, base + [8] * dose)
                if dose < 2:
                    exact = old["reference"] if dose == 0 else old["scans"][0]["joint"]
                    assert exact == {
                        k: r["words"]
                        for k, r in working_books(parent, trial).items()
                        if r["words"]
                    }
                counts, records = read_exposure(
                    parent, trial, outlets, sides, keep=True
                )
                assert sum(counts) == 3 + dose
                output.append(
                    dict(
                        seed=seed,
                        background=name,
                        base=base,
                        dose=dose,
                        collectors=records,
                    )
                )
    return dict(
        planSHA256=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(), arms=output
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Reproduced 12 cleared arms and six outlet books per arm.")
