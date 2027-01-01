"""Register both C and U with B on matched fresh openings."""

import argparse
import gzip
import json
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "circuit_run.py"))
PATH = HERE / "new.json.gz"
PAIR = HERE / "pair.json.gz"


def trials(pair=False):
    if pair:
        for q in range(32):
            yield 5, 0, False, 4, q
        return
    for level, q in product((5, 202), range(32)):
        yield level, 1, False, 4, q


def acquire(pair=False):
    sys.path.insert(0, str(HERE.parents[7]))
    sys.path.insert(0, str(HERE.parents[4]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import (
        registration,
    )

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    refs = (LAB["C"], (-1, 1))
    for design in trials(pair):
        left, books = LAB["capture"](mirror, registration, design, False, refs)
        right, repeat = LAB["capture"](mirror, registration, design, True, refs)
        assert books == repeat
        assert [item[1] for item in left] == [item[1] for item in right]
        if design[0] == 5:
            assert left == right
        yield design, books, left, [item[0] for item in right]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for these comparisons.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="write an absent archive")
    parser.add_argument(
        "--pair", action="store_true", help="replay the separate Level 5 pair test"
    )
    args = parser.parse_args()
    target = PAIR if args.pair else PATH
    raw = json.dumps(list(acquire(args.pair)), separators=(",", ":")).encode()
    if args.record:
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print(sha256(raw).hexdigest())
