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
ROUTE = run_path(str(HERE / "routes.py"))


def trial(key, arm, base, distance, follow=False):
    a, graph, line, tip, path = F["setup"](key, base["gap"], arm)
    assert path == base["path"]
    if follow:
        a.sources = ROUTE["challenge"](graph, path, distance)
    else:
        a.sources = ROUTE["select"](graph, path, distance)
    assert len(set(a.sources)) == 5
    a.mask[:] = 0
    a.mask[a.sources] = [1, 2, 4, 8, 16]
    assert all(u in graph and u % 2 == 0 for u in a.sources)
    original, idx = F["registration"](a, line[7], tip)
    assert all(a.address(u) == original.address(idx[u]) for u in graph)
    run = F["Settlement"](original).advance(reverse=True)
    assert run.settled
    for v, raw in base["books"].items():
        assert np.array_equal(run.words(idx[int(v)])[:120] & 7,
                              np.frombuffer(bytes.fromhex(raw), dtype=np.uint8) & 7)
    paper = {str(u): run.words(idx[u])[:144].tobytes().hex()
             for u in [tip, *graph[tip], *a.sources]}
    known = [r["latestForeignCredit"] for r in islice(run.journal(0), 121)
             if r["kind"] == "credit"]
    return dict(sources=a.sources, distance=distance, tip=tip, gap=base["gap"],
                reverse=False, books=paper, known=known, digest=run.fingerprint())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for name in ("whole", "patch", "follow"):
        if name == "follow":
            controls = D["load"]("whole")[15:30]
            attempts = [trial("whole", 1, row, d, follow=True) for d in (3, 5, 7, 9, 11)
                        for row in controls if row["gap"] in (0, d+2)]
        else:
            controls = D["load"](name)
            attempts = [trial(name, k//15, row, d) for k, row in enumerate(controls)
                        for d in (3, 5, 9, 11) if row["gap"] in (d, d-2)]
        raw = json.dumps(attempts, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / ("route-"+name+".json.gz")
        if opts.record and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(name, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
