"""Read the returning reports on the same settlements with three clock placements."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
CLOCKS = (LAB["H"], (0, -3), (1, -1))
FILE = HERE / "echo.json.gz"


def samples():
    for rot, desc in product(range(3), (False, True)):
        cases = range(3, 256, 4) if not rot and not desc else (3, 15, 51, 63, 255)
        for q in cases:
            yield 202, rot, desc, q


def followup():
    for q in range(3, 256, 4):
        if q not in (3, 15, 51, 63, 255):
            yield 202, 1, True, q
    for q in range(0, 256, 4):
        yield 202, 0, False, q


def acquire(extra):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[6]))
    sys.path.insert(0, str(HERE.parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    from engine import Settlement

    template = run_path(str(LAB["LAB"]["legacy"] / "mirror_run.py"))["template"]
    settings = dict(hands=tuple(tuple(h for h, n in row) for row in LAB["TABLE"]),
                    counts=tuple(n for h, n in LAB["TABLE"][0]), changes=LAB["CHANGES"])
    for design in (followup() if extra else samples()):
        for reverse in (False, True):
            bank, ids, width = LAB["PROBE"]["prepare"](template, design, reverse, **settings)
            bank.advance(reverse=reverse)
            assert bank.settled
            panel = []
            for clock, gate in product(CLOCKS, LAB["GATES"][:2]):
                a, f = registration(bank.a, ids[clock], ids[gate])
                check = Settlement(a).advance(reverse=not reverse)
                assert check.settled
                for u in ids.values():
                    assert a.address(int(f[u])) == bank.a.address(u)
                    assert np.array_equal(check.words(f[u]), bank.words(u))
                pair = []
                for i, u in enumerate((0, a.bea)):
                    stamps = check.front[i, :check.credit[u]].tolist()
                    assert stamps == [e["latestForeignCredit"] for e in check.journal(u)
                                      if e["kind"] == "credit"]
                    limit = 72 if extra else None
                    pair.append((a.address(u), check.words(u)[:limit].tobytes().hex(),
                                 stamps[:limit]))
                panel.append(pair)
            yield design, reverse, bank.fingerprint(), panel


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive once")
    parser.add_argument("--followup", action="store_true", help="replay the parity challenge")
    args = parser.parse_args()
    if args.followup:
        FILE = HERE / "followup.json.gz"
    raw = json.dumps(list(acquire(args.followup)), separators=(",", ":")).encode()
    if args.record:
        with FILE.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest(), FILE.stat().st_size)
