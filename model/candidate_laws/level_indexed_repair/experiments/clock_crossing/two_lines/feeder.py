"""Route a single missing payment to one inlet and collect both clock reports."""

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


WIRE = run_path(str(HERE.parents[1] / "interval_clock" / "wiring.py"))


def setup(key, gap, inlet=None):
    level, origin, reverse, stock = MOUNT["CASES"][key]
    a = prepare(level, seed=78191, placement=1, stock=stock, reverse_priority=reverse)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    lines = MOUNT["enrol"](graph, origin)
    tip, limit = {"whole": (1455, 11), "patch": (2265, 14)}[key]
    line, = [row for row in lines if tip in (row[0], row[-1])]
    clear = WIRE["clearance"](graph)
    if inlet is None:
        outside = set(lines[0]+lines[1]) - {tip}
        allowed = {u: row for u, row in graph.items()
                   if u == tip or (clear[u] >= limit and u not in outside and outside.isdisjoint(row))}
        paths = MOUNT["routes"](allowed, tip, 19)
        path = next(p for p in paths.values() if len(p) == 20)
    else:
        source = sorted(graph[tip])[inlet]
        shield = set(line) - {source, tip}
        for minimum in range(10, -1, -1):
            allowed = {u: row for u, row in graph.items() if u not in shield and
                       (u == source or u != tip and u not in graph[tip] and clear[u] >= minimum)}
            paths = MOUNT["routes"](allowed, source, 26)
            chosen = next((p for p in paths.values() if len(p) == 27), None)
            if chosen:
                break
        assert chosen
        path = [tip] + chosen
    for i, u in enumerate(path[1:], 1):
        a.stock[u] = 4 if i % 2 else 1
        a.hand[u] = (graph[u].index(path[i-1])+1) % 3
    if gap:
        assert gap % 2 == 1
        a.stock[path[gap]] -= 1
    return a, graph, line, tip, path


def sample(key, gap, inlet=None):
    a, graph, line, tip, path = setup(key, gap, inlet)
    bank = Settlement(a).advance()
    assert bank.settled
    digest = bank.fingerprint()
    replay = Settlement(a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    del replay
    words = {u: bank.words(u) for u in graph}
    books = {str(u): words[u][:120].tobytes().hex() for u in line+path[1:]}
    if inlet is not None:
        books.update({str(u): words[u][:120].tobytes().hex() for u in graph[tip]})
    marks = []
    for home in (line[3:12:2] if inlet is None else [line[7]]):
        alt, idx = registration(a, home, tip)
        assert idx[home] == 0 and idx[tip] == alt.bea
        assert all(a.address(u) == alt.address(idx[u]) for u in graph)
        check = Settlement(alt).advance(reverse=True)
        assert check.settled
        assert all(np.array_equal(w, check.words(idx[u])) for u, w in words.items())
        marks.append([home, *[[row["latestForeignCredit"]
                     for row in islice(check.journal(idx[h]), 121) if row["kind"] == "credit"]
                     for h in (home, tip)]])
        del check
    return dict(gap=gap, digest=digest, line=line, path=path, books=books, marks=marks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--detour", action="store_true", help="test each of three inlets")
    parser.add_argument("--case", choices=("whole", "patch"))
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for name in ([opts.case] if opts.case else ("whole", "patch")):
        if opts.detour:
            data = [sample(name, i, side) for side in range(3) for i in (0, *range(1, 28, 2))]
            prefix = "detour-"
        else:
            data = [sample(name, i) for i in (0, *range(1, 20, 2))]
            prefix = "pulse-"
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / (prefix+name+".json.gz")
        if opts.record and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(name, data[0]["path"], sha256(raw).hexdigest(), target.stat().st_size, flush=True)
