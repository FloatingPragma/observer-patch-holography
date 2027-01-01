"""Run the 18 joint intake orders on each of two settled preparations."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE.parents[1] / "circuit.py"))
LAB = TRAIN["LAB"]
C, S, R = LAB["C"], (-1, -4), (-1, -5)
B = LAB["B"]
PATH = HERE / "contacts.json.gz"


def settings():
    return product((5, 202), (1, 2, 3), (3, 4), (4, 5, 6))


def changes(c, s, r):
    # Reader, payer to rank, zero-based position within the priority list.
    return ((C, S, c-1), (S, C, s-3), (R, S, r-4))


def transfers():
    for level, rot, ranks in product((5, 202), (0, 2), ((1, 3, 4), (3, 4, 6))):
        yield level, rot, *ranks


def acquire(cross=False, transfer=False):
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import (
        registration,
    )

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    for design in (transfers() if transfer else settings()):
        level, *rotation, c, s, r = design
        rot = rotation[0] if rotation else 1
        stop = 64 if transfer and level == 5 else LAB["STOP"]
        replicas = []
        for reverse in (False, True):
            _, sites, _, dist, _ = LAB["panel"](level, rot, reverse)

            target = S if cross else B
            refs = (C, R) if cross else (C,)

            def reorder(opening, u, b):
                index = {name: i for i, name in enumerate(opening.names)}

                def station(x):
                    return 2*index[sites[x]] + dist[sites[x]] % 2

                assert u in {station(x) for x in refs} and b == station(target)
                rank = opening.priority.copy()
                for x, y, j in changes(c, s, r):
                    row = list(rank[station(x)])
                    if x == S:
                        row.remove(station(R))
                        row.append(station(R))
                    row.remove(station(y))
                    row.insert(j, station(y))
                    rank[station(x)] = row
                return registration(replace(opening, priority=rank), u, b)

            pairs, words = LAB["capture"](
                mirror, reorder, (level, rot, True, 4, 31), reverse, refs, target=target, stop=stop
            )
            if cross:
                replicas.append(([p[0] for p in pairs], [p[1] for p in pairs], words))
            else:
                replicas.append((*pairs[0], words))
        (finger, marks, words), (other, second, check) = replicas
        assert words == check and marks == second
        assert level == 202 or finger == other
        yield design, [finger, other], marks, words


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create an absent archive")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--cross", action="store_true", help="register C and R separately with S")
    group.add_argument("--transfer", action="store_true", help="test other orientations")
    args = parser.parse_args()
    path = HERE / "cross.json.gz" if args.cross else PATH
    if args.transfer:
        path = HERE / "transfer.json.gz"
    records = acquire(args.cross or args.transfer, args.transfer)
    raw = json.dumps(list(records), separators=(",", ":")).encode()
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
