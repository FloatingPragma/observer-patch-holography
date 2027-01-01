"""Check five persistent labels, changing only the receiver's intake priority."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "feeder.py"))
D = run_path(str(HERE / "detour.py"))
SOURCES = {"whole": [2290, 1428, 2450, 2302, 1526],
           "patch": [1338, 3432, 3444, 2124, 2106]}


def trial(key, arm, base):
    a, graph, line, tip, path = F["setup"](key, base["gap"], arm)
    assert path == base["path"]
    a.sources = SOURCES[key]
    a.mask[:] = 0
    a.mask[a.sources] = [1, 2, 4, 8, 16]
    assert all(u in graph and u % 2 == 0 for u in a.sources)
    original, idx = F["registration"](a, line[7], tip)
    assert all(a.address(u) == original.address(idx[u]) for u in graph)
    result = []
    for reverse in (False, True):
        if reverse:
            original.priority[idx[tip]] = original.priority[idx[tip]][::-1].copy()
        run = F["Settlement"](original).advance(reverse=reverse)
        assert run.settled
        for v, raw in base["books"].items():
            if reverse and int(v) == tip:
                continue
            assert np.array_equal(run.words(idx[int(v)])[:120] & 7,
                                  np.frombuffer(bytes.fromhex(raw), dtype=np.uint8) & 7)
        for k, u in enumerate(a.sources):
            entry = next(run.journal(idx[u]))
            assert entry["labels"] == 1 << k
        paper = {str(u): run.words(idx[u])[:120].tobytes().hex()
                 for u in [tip, *graph[tip], *a.sources]}
        known = [r["latestForeignCredit"] for r in islice(run.journal(0), 121)
                 if r["kind"] == "credit"]
        result.append(dict(reverse=reverse, books=paper, known=known, digest=run.fingerprint()))
        del run
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=SOURCES)
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for name in ([opts.case] if opts.case else SOURCES):
        controls = D["load"](name)
        attempts = [trial(name, k//15, row) for k, row in enumerate(controls)]
        raw = json.dumps(dict(sources=SOURCES[name], trials=attempts),
                         sort_keys=True, separators=(",", ":")).encode()
        target = HERE / ("label-"+name+".json.gz")
        if opts.record and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(name, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
