"""Calibrate on matched tickets with the peer clock columns covered."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
read = run_path(str(HERE / "read.py"))
kernel = run_path(str(HERE.parent / "two_lines" / "acquire.py"))


def acquire(key):
    level, centre, reverse, stock = read["R"]["MOUNT"]["CASES"][key]
    options = dict(level=level, seed=78193, placement=1, stock=stock,
                   reverse_priority=reverse)
    a = kernel["prepare"](**options)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    panel = list(read["enrol"](graph, centre))
    run = kernel["Settlement"](a).advance()
    assert run.settled
    digest = run.fingerprint()
    replay = kernel["Settlement"](a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    del replay
    words = {u: run.words(u) for u in graph}
    books = {str(u): [graph[u], a.priority[u].tolist(), w[:180].tobytes().hex()]
             for u, w in words.items()}
    reports = []
    monitors = {}
    for u, x, y, *neighbours in panel:
        for peer in neighbours:
            if str(peer) in monitors:
                continue
            b, idx = kernel["registration"](a, centre, peer)
            assert idx[centre] == 0 and idx[peer] == b.bea
            assert all(a.address(v) == b.address(idx[v]) for v in graph)
            check = kernel["Settlement"](b).advance(reverse=True)
            assert check.settled
            assert all(np.array_equal(w, check.words(idx[v])) for v, w in words.items())
            monitors[str(peer)] = [
                [e["latestForeignCredit"] for e in islice(check.journal(idx[h]), 301)
                 if e["kind"] == "credit"] for h in (centre, peer)]
            del check
        reports.append([u, x, y, *neighbours])
    roster = [centre, *(p[0] for p in panel), *map(int, monitors)]
    return dict(law=kernel["VERSION"], options=options, centre=centre,
                names={str(u): a.address(u) for u in roster}, monitors=monitors,
                digest=digest, books=books, reports=reports)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for name in ("whole", "patch", "thin"):
        data = acquire(name)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / (name+".json.gz")
        if opts.record and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(name, len(data["reports"]), sha256(raw).hexdigest(), target.stat().st_size, flush=True)
