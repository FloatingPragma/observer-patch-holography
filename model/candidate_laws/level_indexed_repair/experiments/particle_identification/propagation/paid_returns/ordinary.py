"""An ordinary full opening selected only by the six registered first doors."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
hexagon = run_path(str(HERE / "hexagon.py"))
ARCHIVE = HERE / "ordinary.json.gz"
DOORS = [5484, 5434, 5497, 5429, 5474, 5479]
STARTS = [0, 1, 0, 1, 0, 0]


def select():
    seed = 100000
    while True:
        opening = np.random.default_rng(seed).integers(3, size=max(DOORS) + 1, dtype=np.int32)
        if list(opening[DOORS]) == STARTS:
            return seed
        seed += 1


def acquire():
    seed = select()
    a = hexagon["whole"]["complete"](6, seed)
    assert list(a.hand[DOORS]) == STARTS and np.all(a.stock[a.active] == 4)
    sample = hexagon["capture"](a, 5474, False)
    assert hexagon["capture"](a, 5474, True) == sample
    return seed, sample


def compare(raw):
    seed, (digest, size, payload) = json.loads(raw)
    assert seed == select() and len(bytes.fromhex(digest)) == 32
    assert 0 < size <= 1_000_000_000
    a = hexagon["whole"]["complete"](6, seed)
    books = {int(u): bytes.fromhex(b) for u, b in payload.items()}
    assert sorted(books) == hexagon["sites"](a, 5474) and all(len(b) == 96 for b in books.values())
    result = hexagon["report"](books, 5474, a.priority[5474])
    hexagon["confirm"](a, books, 5474)
    assert [next(b & 7 for b in books[u] if b & 7 < 3) for u in DOORS] == STARTS
    return seed, size, result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(acquire(), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), compare(raw))
