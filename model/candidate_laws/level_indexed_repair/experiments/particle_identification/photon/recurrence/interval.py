"""Acquire matched early and fourth sample books, with both intake priorities."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
run = runpy.run_path(str(HERE / "acquire.py"))["run"]


def acquire(held):
    shots = {}
    early = (0, 4, 6, 8) if held else (0, 4, 6, 8, 10)
    late = (0, 54, 56, 58, 60, 62) if held else (0, 54, 56, 58, 60, 62, 64)
    for sample, lengths in (("first", early), ("fourth", late)):
        for side in (0, 1):
            for length in lengths:
                for reverse in (0, 1):
                    args = side, 1, length, 0, 1765, sample == "first", reverse, held
                    result = run(12, *args)
                    assert result == run(13, *args)
                    books, doors, reports = result
                    shots[f"{sample}/{side}/{length}/{reverse}"] = dict(
                        books=books,
                        clockReports={"1765": reports},
                        gatePriority=doors["1765"][1],
                    )
    return shots


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--held", action="store_true", help="use the held source guide")
    args = parser.parse_args()
    shots = acquire(args.held)
    encoded = json.dumps(shots, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("held.json.gz" if args.held else "interval.json.gz")
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print(f"{len(shots)} sampling and priority conditions reproduced on both collars.")
