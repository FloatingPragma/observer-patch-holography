"""Give every possible cashier the same appointment after each source release."""

import argparse
from dataclasses import replace
import gzip
from itertools import pairwise
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(
    str(
        HERE.parents[2]
        / "experiments/particle_identification/three_deposits/acquire.py"
    )
)
ROUTE = LAB["ROUTE"]
CHECKS = [ROUTE[i] for i in (1, 3, 6)] + [1843, 1895]


def acquire(collar):
    output = {"rosters": {}, "trials": {}, "appointment": CHECKS}
    for p in (0, 1):
        mesh, _, sites = LAB["mounting"](1841, 0, 6 + collar, bool(p), True)
        home = {h: i for i, h in enumerate(mesh.names)}

        def loc(u):
            return 2 * home[u // 2] + u % 2

        roster = output["rosters"][str(p)] = {}
        for length in (1, 3, 6):
            hand, stock = mesh.hand.copy(), mesh.stock.copy()
            for u, v in pairwise(ROUTE[: length + 2]):
                hand[loc(u)] = LAB["chart"](u).index(v)
                stock[loc(u)] = int(u != ROUTE[length])
            base = LAB["Settlement"](replace(mesh, hand=hand, stock=stock)).advance()
            assert base.settled and not LAB["snapshot"](base).any()
            for mask in range(4):
                deposits = [u for i, u in enumerate(sites["inputs"]) if mask & (1 << i)]
                opened, release = LAB["stage"](base, deposits, loc, roster)
                _, receipts = LAB["stage"](opened, CHECKS, loc, roster)
                output["trials"][f"{p}/{length}/{mask}"] = {
                    "release": release,
                    "tasks": receipts,
                }
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    output = acquire(1)
    assert output == acquire(3)
    raw = json.dumps(output, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "matched.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All five cashier appointments fixed on 24 arms across two physical collars.")
