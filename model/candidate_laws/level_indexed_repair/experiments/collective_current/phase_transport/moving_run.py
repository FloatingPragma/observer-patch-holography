"""Settle both branch launches with a choice of two interceptions."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
probe = run_path(str(HERE / "probe_run.py"))
lab = probe["lab"]
FILE = HERE / "moving.json.gz"
HANDS = ((0,) * 6, (1, 1, 1, 1, 1, 2))
COUNTS = (1, 2, 2, 1, 2, 1)
CHANGES = (
    ((-5, -1), (-4, -1), (-3, 0), 1),
    ((-4, 1), (-3, 1), (-3, 0), 1),
    ((0, -3), (-1, -4), (-2, -4), -1),
    ((1, -4), (0, -5), (-1, -5), -1),
)


def trials():
    yield from product((5, 202), range(3), (False, True), range(12))


def limits(level):
    return (5, 10) if level == 5 else (7, 18)


def replay():
    template = run_path(str(lab["legacy"] / "mirror_run.py"))["template"]
    for design in trials():
        radius, stop = limits(design[0])
        settings = dict(hands=HANDS, counts=COUNTS, changes=CHANGES, radius=radius)
        first, inner = probe["capture"](template, design, False, stop, **settings)
        second, outer = probe["capture"](template, design, True, stop, **settings)
        assert first == second
        if design[0] == 5:
            assert inner == outer
        yield design, inner, outer, first


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay()), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
