"""Close just the outer contacts of the complete six-level preparations."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
study = run_path(str(HERE / "joint.py"))
ARCHIVE = HERE / "edge.json.gz"
TRIALS = [d for d in study["designs"]() if d[-1]]


def trim(whole):
    a = study["runs"]["window"](False, whole.seed)
    n = a.sink
    assert a.names == whole.names[:n//2] and a.bea == whole.bea
    assert np.array_equal(a.active[:n], whole.active[:n])
    assert np.array_equal(a.near[:n], np.minimum(whole.near[:n], n))
    priority = whole.priority[:n].copy()
    priority[priority >= n] = -1
    assert np.array_equal(a.priority[:n], priority)
    crossing = (whole.near[:n] >= n) & (whole.near[:n] < whole.sink)
    assert crossing[a.active[:n]].any()
    for name in ("stock", "hand", "mask"):
        getattr(a, name)[:n] = getattr(whole, name)[:n]
    return replace(a, level=whole.level, sources=[u for u in whole.sources if u < n])


def acquire():
    for d in TRIALS:
        a = trim(study["prepare"](d))
        sample = study["capture"](a, d[0], False)
        assert study["capture"](a, d[0], True) == sample
        yield d, sample


def compare(raw):
    results = []
    data = json.loads(gzip.decompress(study["ARCHIVE"].read_bytes()))
    full = [row for row in data if row[0][-1]]
    for d, (spec, cut), (original, whole) in zip(TRIALS, json.loads(raw), full, strict=True):
        assert tuple(spec) == tuple(original) == d
        a = study["prepare"](d)
        pair = []
        for booking, (digest, size, payload) in ((a, whole), (trim(a), cut)):
            assert 0 < size <= 1_000_000_000 and len(bytes.fromhex(digest)) == 32
            books = {int(k): bytes.fromhex(b) for k, b in payload.items()}
            assert sorted(books) == study["sites"](booking, d[0])
            assert all(len(b) == 216 for b in books.values())
            report, _, widths = study["observe"](booking, books, d[0])
            pair.append((report, widths))
        results.append(tuple(pair))
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), compare(raw))
