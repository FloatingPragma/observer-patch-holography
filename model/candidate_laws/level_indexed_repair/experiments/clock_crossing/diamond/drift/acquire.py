"""Settle before reading. Reindex monitors in replicas of the same release."""

import argparse
from gzip import compress, decompress
from hashlib import sha256
from itertools import islice, pairwise
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "two_lines/acquire.py"))
D = run_path(str(HERE.parent / "read.py"))
M = run_path(str(HERE / "mount.py"))


def register(a, graph, links, words):
    # The emitter and the receiving station are both even. The second
    # native monitor must be odd. Use the last payer on a shortest path.
    network = {u: set(row) - {a.sink} for u, row in graph.items()}
    for src, dst in links:
        dist = M["distance"](network, [src])
        peer = min(v for v in graph[dst] if dist[v] == dist[dst]-1)
        assert src != 0 and peer != a.bea
        b, idx = LAB["registration"](a, src, peer)
        assert idx[src] == 0 and idx[peer] == b.bea
        assert all(a.address(u) == b.address(idx[u]) for u in graph)
        run = LAB["Settlement"](b).advance(reverse=True)
        assert run.settled
        assert all(np.array_equal(w, run.words(idx[u])) for u, w in words.items())
        degree = sum(v != a.sink for v in graph[peer])
        report = [e["latestForeignCredit"] for e in islice(run.journal(b.bea), 150)
                  if e["kind"] == "credit"][:25*degree]
        assert len(report) == 25*degree
        yield [src, dst, peer, a.address(peer), report]
        del run


def acquire(level, reversed_priority, plates=False):
    options = dict(level=level, seed=61725, stock=1, placement=1,
                   reverse_priority=reversed_priority)
    a = LAB["prepare"](**options)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    adj = D["neighbourhood"](graph)
    centre, x, y, panel = M["layout"](adj)
    for u, row in graph.items():
        missing = row.count(a.sink)
        a.stock[u] = 1 + 25*missing if u % 2 else 4 + 24*missing
    print(level, reversed_priority, centre, x, y, int(a.stock.sum()), flush=True)
    run = LAB["Settlement"](a).advance()
    assert run.settled
    digest = run.fingerprint()
    replay = LAB["Settlement"](a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    del replay
    words = {u: run.words(u) for u in graph}
    books = {str(u): [graph[u], a.priority[u].tolist(),
                      w[:25*(6-graph[u].count(a.sink))].tobytes().hex()]
             for u, w in words.items()}
    if plates:
        experiment = run_path(str(HERE / "plates.py"))
        chart = M["chart"](adj, centre, x, y)
        links = experiment["links"](chart)
        old = experiment["V"]["load"](level)[0]
        assert old["digest"] == digest and old["books"] == books
        return dict(digest=digest, names={str(u): a.address(u) for u, _ in links},
                    reports=list(register(a, graph, links, words)))
    roster = sorted(set(panel.values()))
    links = [(panel[M["at"](*start)], panel[M["at"](*end)])
             for path in (M["GO"], M["BACK"]) for start, end in pairwise(path)]
    reports = [] if reversed_priority else list(register(a, graph, links, words))
    return dict(law=LAB["VERSION"], options=options, sink=a.sink,
                funds=int(a.stock.sum()), names={str(u): a.address(u) for u in roster},
                digest=digest, books=books, reports=reports)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=(4, 202))
    parser.add_argument("--record", action="store_true", help="create missing archives")
    parser.add_argument("--plates", action="store_true", help="remount the stationary arms")
    opts = parser.parse_args()
    for level in ([opts.level] if opts.level else [4, 202]):
        data = acquire(level, False, True) if opts.plates else [acquire(level, rev) for rev in (False, True)]
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        stem = "corners" if opts.plates else "level"
        target = HERE / f"{stem}{level}.json.gz"
        if opts.record and not target.exists():
            with target.open("xb") as file:
                file.write(compress(raw, mtime=0))
        assert raw == decompress(target.read_bytes())
        print(level, stem, sha256(raw).hexdigest(),
              target.stat().st_size, flush=True)
