"""Collect primary books and independent monitor placements on settled spheres."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE / "mount.py"))
sys.path.insert(0, str(HERE.parents[5]))
from model.candidate_laws.level_indexed_repair import VERSION, Settlement, prepare
from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration


def acquire(key):
    level, origin, reverse, stock = MOUNT["CASES"][key]
    options = dict(level=level, seed=78191, placement=1, stock=stock,
                   reverse_priority=reverse)
    a = prepare(**options)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    lines = MOUNT["enrol"](graph, origin)
    roster = sorted(set(lines[0]+lines[1]))
    assert 0 not in roster and a.bea not in roster
    run = Settlement(a).advance()
    assert run.settled
    digest = run.fingerprint()
    replay = Settlement(a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    del replay
    words = {u: run.words(u) for u in graph}
    books = {str(u): [graph[u], a.priority[u].tolist(), w[:144].tobytes().hex()]
             for u, w in words.items()}
    monitors = []
    for line in lines:
        for tip in (line[0], line[-1]):
            for home in line[3:12:2]:
                b, idx = registration(a, home, tip)
                assert idx[home] == 0 and idx[tip] == b.bea
                assert all(a.address(u) == b.address(idx[u]) for u in graph)
                trial = Settlement(b).advance(reverse=True)
                assert trial.settled
                assert all(np.array_equal(w, trial.words(idx[u])) for u, w in words.items())
                reports = [[e["latestForeignCredit"] for e in islice(trial.journal(idx[h]), 144)
                            if e["kind"] == "credit"] for h in (home, tip)]
                monitors.append([home, tip, *reports])
                del trial
    return dict(law=VERSION, options=options, lines=lines, digest=digest,
                names={str(u): a.address(u) for u in roster}, books=books, monitors=monitors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=MOUNT["CASES"])
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for name in ([opts.case] if opts.case else MOUNT["CASES"]):
        data = acquire(name)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / (name+".json.gz")
        if opts.record and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(name, data["lines"], sha256(raw).hexdigest(), target.stat().st_size, flush=True)
