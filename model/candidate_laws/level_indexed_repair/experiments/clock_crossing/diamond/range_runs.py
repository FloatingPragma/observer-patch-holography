"""Confirm the arm comparisons in new native runs and monitor an inset on each path."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "four.py"))
kernel = run_path(str(HERE.parent / "two_lines" / "acquire.py"))


def acquire(key):
    level, centre, reverse, stock = proof["R"]["R"]["MOUNT"]["CASES"][key]
    options = dict(level=level, seed=78197, placement=1, stock=stock,
                   reverse_priority=reverse)
    a = kernel["prepare"](**options)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    arms = proof["arms"](graph, centre)
    assert arms
    pairs = list(proof["insets"](graph, centre, arms))
    run = kernel["Settlement"](a).advance()
    assert run.settled
    digest = run.fingerprint()
    replay = kernel["Settlement"](a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    del replay
    words = {u: run.words(u) for u in graph}
    books = {str(u): [graph[u], a.priority[u].tolist(), w[:216].tobytes().hex()]
             for u, w in words.items()}
    reports = []
    for u, v, peer in pairs:
        b, idx = kernel["registration"](a, u, peer)
        assert idx[u] == 0 and idx[peer] == b.bea
        assert all(a.address(w) == b.address(idx[w]) for w in graph)
        check = kernel["Settlement"](b).advance(reverse=True)
        assert check.settled
        assert all(np.array_equal(words[w], check.words(idx[w])) for w in graph)
        marks = [[e["latestForeignCredit"] for e in islice(check.journal(idx[h]), 217)
                  if e["kind"] == "credit"] for h in (u, peer)]
        reports.append([u, v, peer, *marks])
        del check
    roster = sorted({z for p in pairs for z in p})
    return dict(law=kernel["VERSION"], options=options, centre=centre,
                names={str(u): a.address(u) for u in roster}, digest=digest,
                books=books, reports=reports)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for name in ("whole", "patch", "thin"):
        data = acquire(name)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / ("range-"+name+".json.gz")
        if opts.record and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(name, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
