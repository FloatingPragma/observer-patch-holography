"""Repeat the 21 and 55 phase preparations with one larger initial deposit."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "acquire.py"))
FOUR = run_path(
    str(HERE.parents[3] / "experiments/tidal_shape/reply_area/four/acquire.py")
)


def capture(extended):
    for level, sites in THREE["PATHS"]:
        for seed in (1477, 2026):
            for order in (False, True):
                yield THREE["measure"](
                    level, sites, seed, order, 25000 if extended else 9000, 0
                )
    for level, sites, branches in FOUR["LAYOUTS"]:
        for d in branches:
            for order in (False, True):
                yield FOUR["measure"](
                    level, sites, d, 170000 if extended else 60000, order
                )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    for extended in (False, True):
        books = HERE / ("restart.json.gz" if extended else "books.json.gz")
        raw = (
            json.dumps(list(capture(extended)), sort_keys=True, separators=(",", ":"))
            + "\n"
        ).encode()
        if sys.argv[1:] and not books.exists():
            with books.open("xb") as out:
                out.write(gzip.compress(raw, compresslevel=5, mtime=0))
        assert gzip.decompress(books.read_bytes()) == raw
        print(sha256(raw).hexdigest(), len(raw), "uncompressed bytes")
