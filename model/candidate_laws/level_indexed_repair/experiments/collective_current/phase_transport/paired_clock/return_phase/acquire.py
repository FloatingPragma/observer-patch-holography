"""New orientations of the returning circuit. Compare two independent registrations."""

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
PATH = HERE / "held.json.gz"


def trials():
    for level, (rot, desc), fixed, mask in product(
        (5, 202), ((0, True), (2, False)), (0, 16), (3, 6, 9, 12, 0, 5, 10, 15)
    ):
        yield level, rot, desc, 4, mask + fixed


def acquire():
    sys.path.insert(0, str(HERE.parents[7]))
    sys.path.insert(0, str(HERE.parents[4]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import (
        registration,
    )

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    for design in trials():
        left, books = LAB["capture"](mirror, registration, design, False)
        right, repeat = LAB["capture"](mirror, registration, design, True)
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
    args = parser.parse_args()
    raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
    if args.record:
        with PATH.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(PATH.read_bytes())
    print(sha256(raw).hexdigest())
