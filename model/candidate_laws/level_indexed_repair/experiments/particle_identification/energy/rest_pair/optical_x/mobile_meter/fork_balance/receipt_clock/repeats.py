"""Check finite orders at equal budgets using actual repeated admissions on one cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def campaign(width, sense):
    flight, (_, cut) = A["FORK"]["catch"](width, sense, A["P"], True)
    rows = {}
    for label, dose in (("P", 23), ("N", 23), ("W", 46), ("N", 46), ("Z", 46)):
        rows[f"{dose}{label}"] = A["CLOCK"]["survey"](cut, A["P"], "branch", ((A[label], dose),))
    return dict(flight=flight, rows=rows)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("usage: python -IB repeats.py [--record]")
    archive = {}
    for width, sense in ((5, 1), (6, -1)):
        archive[f"{width}/{sense}"] = campaign(width, sense)
        print(width, sense, flush=True)
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "repeats.json.gz"
    if sys.argv[1:] and not destination.exists():
        destination.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == raw
