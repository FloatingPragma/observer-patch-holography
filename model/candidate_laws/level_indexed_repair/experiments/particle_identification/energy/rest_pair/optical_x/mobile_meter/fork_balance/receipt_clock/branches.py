"""Apply the same readout before and after N's alternate payments to W and Z."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def campaign(width, sense, receiver):
    flight, (before, after) = A["FORK"]["catch"](width, sense, receiver, True)
    def compare(cut, buyer):
        return {mode: A["CLOCK"]["survey"](cut, buyer, "branch", mode)
                for mode in ("parked", "release", "replacement")}
    return dict(flight=flight, before=compare(before, A["N"]), after=compare(after, receiver))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("usage: python -IB branches.py [--record]")
    archive = {}
    for width, sense in ((5, 1), (6, -1)):
        for label, site in (("W", A["W"]), ("Z", A["Z"])):
            archive[f"{width}/{sense}/{label}"] = campaign(width, sense, site)
            print(width, sense, label, flush=True)
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "branches.json.gz"
    if sys.argv[1:] and not destination.exists():
        destination.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == raw
