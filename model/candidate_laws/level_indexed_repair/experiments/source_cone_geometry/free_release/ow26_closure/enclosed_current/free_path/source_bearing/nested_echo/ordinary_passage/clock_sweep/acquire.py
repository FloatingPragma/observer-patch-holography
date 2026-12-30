"""Acquire each local-cut arm in both native service enumerations."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
cases = run_path(str(HERE / "protocol.py"))["cases"]


def run(path, amount):
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record stores a new acquisition.")
    opening = PARENT["LAB"]["opening"]()
    arms = {}
    for name, trigger in cases().items():
        record = PARENT["acquire"](opening, trigger, reverse=False, amount=amount)
        assert record == PARENT["acquire"](opening, trigger, reverse=True, amount=amount)
        arms[name] = record
    raw = json.dumps(arms, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced", len(arms), "locally triggered purchases with ordinary service",
          "in each enumeration.")


if __name__ == "__main__":
    run(HERE / "books.json.gz", amount=1)
