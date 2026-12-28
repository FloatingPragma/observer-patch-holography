"""Acquire near beacons with the same funded opening as the archived far beacon."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import CYCLES, contact, engine


def acquire_near():
    records = []
    for level in (4, 5):
        opening = engine.prepare(level, stock=1, seed=1477)
        for condition in ("prompt", "wait"):
            row = contact(opening, 2, condition, CYCLES)
            if row["responder"]["degree"] != 3 or row["distance"] != 2:
                raise ValueError("Unexpected beacon or contact distance")
            records.append(row)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    archive = HERE / "near.json.gz"
    rows = acquire_near()
    if args.write:
        archive.write_bytes(gzip.compress(json.dumps(rows, separators=(",", ":")).encode(), mtime=0))
    elif rows != json.loads(gzip.decompress(archive.read_bytes())):
        raise ValueError("Native records differ from the archive")
    print("Four nearby-beacon preparations checked on whole Levels 4 and 5")
