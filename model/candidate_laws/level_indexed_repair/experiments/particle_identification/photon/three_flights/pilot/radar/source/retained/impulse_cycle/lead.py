"""Acquire an identified earlier emission for the near-launch recoil clock."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def acquire(width):
    result = {}
    for key, bank, loc, _, _ in LAB["openings"](width):
        prefix = LAB["pages"](bank, loc)
        flight = LAB["reserve"](bank, {loc[1950]: 2})
        LAB["advance"](flight)
        assert LAB["pages"](flight, loc) == prefix
        LAB["advance"](flight, {loc[1950]: 1})
        result[key] = LAB["increments"](prefix, LAB["pages"](flight, loc))
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    rows = acquire(2)
    assert rows == acquire(3)
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "lead.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(len(rows), "free precursor trials on each collar")
