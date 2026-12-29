"""Two independently reversible paid loops on the six-stripe preparation."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
moving = run_path(str(HERE / "moving_run.py"))
probe = moving["probe"]
FILE = HERE / "rings.json.gz"
CHANGES = moving["CHANGES"][:2] + (((-5, 2), (-4, 2), (-4, 1), 1),)


def trials():
    yield from product((5, 202), range(3), (False, True), range(6), range(4))


def limits(level):
    return ((7, 8), (1, 14)) if level == 5 else ((8, 18), (4, 22))


def tilts(bits):
    for j in (0, 1):
        if bits & (1 << j):
            d = 3 * j - 3
            yield (d + 2, -1), -1
            yield (d + 1, -3), -1
            yield (d, -2), 1


def capture(template, design, reverse):
    level, rotation, desc, setting, bits = design
    bank, index, size = probe["prepare"](
        template, (level, rotation, desc, setting), reverse,
        hands=moving["HANDS"], counts=moving["COUNTS"], changes=CHANGES,
        tilts=tilts(bits), wide=level == 202)
    snapshots = []
    previous = 0
    for radius, stop in limits(level):
        assert size >= radius + stop
        bank.advance(limit=stop - previous, reverse=reverse)
        assert not bank.settled
        panel = [index[x] for x in probe["rim"](level, rotation, radius)]
        snapshots.append({u: bank.words(u).tobytes() for u in panel})
        previous = stop
    bank.advance(reverse=reverse)
    assert bank.settled
    for panel in snapshots:
        for u, word in panel.items():
            assert bank.words(u).tobytes().startswith(word)
    return [[w.hex() for w in panel.values()] for panel in snapshots], bank.fingerprint()


def replay():
    template = run_path(str(moving["lab"]["legacy"] / "mirror_run.py"))["template"]
    for design in trials():
        first, inner = capture(template, design, False)
        second, outer = capture(template, design, True)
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
