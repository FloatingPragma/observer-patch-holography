"""Enroll every ordered three-source partition and its parent-deleted control."""

import argparse
import gzip
from itertools import permutations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from outlets.three_captures.acquire import exposure, mounting


def plans():
    schedules = set()
    for ordered in permutations(range(3)):
        for cuts in range(4):
            blocks = [[]]
            for i, arm in enumerate(ordered):
                if i and cuts & (1 << (i - 1)):
                    blocks.append([])
                blocks[-1].append(arm)
            schedules.add(tuple(tuple(sorted(b)) for b in blocks))
    assert len(schedules) == 13
    blanks = {
        tuple(tuple(i for i in b if i) for b in seq if any(b)) for seq in schedules
    }
    assert len(blanks) == 3
    return sorted(schedules | blanks)


def acquire(radius):
    result = {}
    for h in (1841, 330):
        for rot in range(3):
            for asc in (False, True):
                mount = mounting(h, rot, radius, asc, True)
                roster = {}
                rows = {}
                for seq in plans():
                    name = "/".join("".join(map(str, b)) for b in seq)
                    rows[name] = exposure(mount, seq, roster, sealed=True)
                result[f"{h}/{rot}/{int(asc)}"] = dict(
                    sites=mount[2], rosters=roster, trials=rows
                )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    packed = json.dumps(acquire(3), sort_keys=True, separators=(",", ":"))
    assert packed == json.dumps(acquire(5), sort_keys=True, separators=(",", ":"))
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(packed.encode(), mtime=0))
    assert gzip.decompress(path.read_bytes()).decode() == packed
    print(
        "192 exposures and work queries agree on both complete-sphere physical collars."
    )
