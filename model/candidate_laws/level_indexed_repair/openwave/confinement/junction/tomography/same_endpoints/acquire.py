"""Acquire the four comparison paths and matched end-to-end detour at each split."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = runpy.run_path(str(HERE.parent / "acquire.py"))
PLAN = runpy.run_path(str(HERE / "read.py"))


def acquire(mode, groups):
    lengths = [len(paths) for paths in groups.values()]
    paths = [p for cases in groups.values() for p in cases]
    exposures = SOURCE["acquire"](mode == "reversed", paths)
    start = 0
    result = {}
    for u, n in zip(groups, lengths):
        result[u] = exposures[start : start + n]
        start += n
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    _, groups = PLAN["programmes"]()
    books = {name: acquire(name, groups) for name in ("ordinary", "reversed")}
    raw = json.dumps(books, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched all six four-pair preparations and six direct/detour controls.")
