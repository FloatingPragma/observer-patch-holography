"""Fresh two-path ranging trials on complete spheres."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def lanes(t):
    x = 4*t
    return ([7, 2, 25, 12, 15, 10, 27, 30, 29, 18],
            [2*t+1, x, x+7, x+2, x+25, x+12, x+15, x+10, x+27, x+30])


def prepare(level, priority, left, right):
    t = 2 * 4**level
    base = LAB["prepare"](level, seed=1477, reverse_priority=bool(priority))
    a = replace(base, bea=2*t+3)
    a.stock[0] = 6
    watched = {0, t+1, 3*t, 4, a.bea, 2*t+6, 2*t+24}
    for path, loss in zip(lanes(t), (left, right), strict=True):
        dest = 0
        for u in path:
            assert a.active[u] and u not in watched
            watched.add(u)
            a.hand[u] = (a.near[u].tolist().index(dest)+1) % 3
            a.stock[u] = 1 if u % 2 else 4
            dest = u
        if loss:
            a.stock[path[2*loss-1]] -= 1
    return a, sorted(watched)


def capture(a, sites, reverse):
    b = LAB["P"].Settlement(a).advance(reverse=reverse)
    return evidence(a, sites, b)


def evidence(a, sites, b):
    assert b.settled and (b.stock[a.active] == 1).all()
    digest = sha256()
    for array in (b.start, b.tape, b.page, b.front, b.known):
        digest.update(memoryview(array).cast("B"))
    return dict(words={str(u): b.words(u)[:54].tobytes().hex() for u in sites},
                marks=[b.front[i, :min(24, int(b.credit[u]))].tolist()
                       for i, u in enumerate((0, a.bea))],
                events=len(b.tape), sha256=digest.hexdigest())


def collect(extra=False):
    records = {}
    for level, priority in product((3,) if extra else (2, 3, 4), (0, 1)):
        rows = {}
        for left, right in product((0, 3, 4, 5), repeat=2):
            a, sites = prepare(level, priority, left, right)
            if extra:
                sites = [275, 284]
            data = capture(a, sites, False)
            assert capture(a, sites, True) == data
            rows[f"{left}/{right}"] = data
        chart = {str(h): [a.near[h].tolist(), a.priority[h].tolist()] for h in sites}
        records[f"{level}/{priority}"] = dict(chart=chart, rows=rows)
        print(level, priority, flush=True)
    return records


def archive(path, data, record):
    if record:
        with path.open("xb") as file:
            file.write(gzip.compress(json.dumps(data, sort_keys=True).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--collector", action="store_true", help="Audit the extra Level 3 gap.")
    args = parser.parse_args()
    path = HERE / ("collector.json.gz" if args.collector else "radar.json.gz")
    archive(path, collect(args.collector), args.record)
