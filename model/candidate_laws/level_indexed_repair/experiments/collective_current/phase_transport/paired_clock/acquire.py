"""Settle the two-branch clock preparations with the unmodified v0.1 service."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
PROBE = run_path(str(HERE.parent / "probe_run.py"))
LAB = PROBE["lab"]
EVEN = ((0, 1), (2, 1), (2, 2), (0, 1), (2, 2), (2, 2), (1, 1), (2, 2))
ODD = ((2, 2), (1, 1), (1, 1), (0, 2), (0, 2), (0, 1), (0, 1), (0, 2))
TABLE = tuple(row[3:]+row[:3] for row in (EVEN, ODD))
REST = (((1, -1), (0, -2), (0, -3)), ((-1, -2), (-2, -3), (-1, -2)))
FLIGHT = (((4, 2), (3, 1), (2, 1)), ((5, 4), (4, 3), (3, 3)))
CHANGES = tuple((*row, 1) for row in REST) + tuple(
    (*((a+i, b) for a, b in row), 1) for i in (0, 3, 6) for row in FLIGHT
)
S, H = (0, -2), (-1, -2)
GATES = ((2, 2), (-1, 2), (-4, 2))
FILE = HERE / "books.json.gz"


def trials():
    for level in (5, 202):
        for rotation, desc in product(range(3), (False, True)):
            if not rotation and not desc:
                settings = range(16 if level == 5 else 256)
            else:
                settings = (0, 3, 12, 15) if level == 5 else (0, 3, 12, 15, 51, 63, 243, 252, 255)
            for q in settings:
                yield level, rotation, desc, q


def limits(level):
    return (3, 12) if level == 5 else (7, 18)


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[6]))
    sys.path.insert(0, str(HERE.parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    template = run_path(str(LAB["legacy"] / "mirror_run.py"))["template"]
    settings = dict(hands=tuple(tuple(h for h, n in row) for row in TABLE),
                    counts=tuple(n for h, n in TABLE[0]), changes=CHANGES)
    for design in trials():
        level, rot, desc, q = design
        radius, stop = limits(level)
        bank, ids, width = PROBE["prepare"](template, design, False, **settings)
        assert width >= radius+stop
        bank.advance(limit=stop)
        assert not bank.settled
        panel = PROBE["rim"](level, rot, radius)
        words = [bank.words(ids[x]).tobytes() for x in panel]
        bank.advance()
        assert bank.settled
        for x, word in zip(panel, words, strict=True):
            assert bank.words(ids[x]).tobytes().startswith(word)
        inner = bank.fingerprint()
        other, outer = PROBE["capture"](template, design, True, stop, radius=radius, **settings)
        assert [w.hex() for w in words] == other
        if level == 5:
            assert inner == outer

        reports = []
        if q in (0, 3, 12, 15, 51, 63, 195, 207, 243, 252, 255):
            # One physical placement per receiver, keeping the complete books fixed.
            for x in (S, *GATES[:2 if level == 5 else 3]):
                a, f = registration(bank.a, ids[H], ids[x])
                check = Settlement(a).advance(reverse=True)
                assert check.settled
                for u in ids.values():
                    assert a.address(int(f[u])) == bank.a.address(u)
                    assert np.array_equal(check.words(f[u]), bank.words(u))
                reports.append([e["latestForeignCredit"]
                                for e in islice(check.journal(a.bea), 36)
                                if e["kind"] == "credit"])
        yield design, inner, outer, other, reports


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive once")
    args = parser.parse_args()
    raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
    if args.record:
        with FILE.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest(), FILE.stat().st_size)
