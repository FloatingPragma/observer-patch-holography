"""Acquire one continuous detector record, with no reset between its windows."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
TEST = run_path(str(HERE / "sequence.py"))
R = TEST["R"]
WORK, EDGES = R["WORK"], R["EDGES"]


def run(opening, ids, stop, retire, extras, *, reserve_grants=False, withdraw=()):
    # Reuse only the common optical catch before installing the laboratory.
    b = A["clone"](opening, ids, space=9000, roster=A["SCOPE"] | R["SITES"])
    lab = A["Lab"](b, ids)
    prep = []
    for u, v in zip(A["GUIDE"], (*A["GUIDE"][1:], A["END"]), strict=True):
        lab.face(u, v, prep)
    initial = lab.price_state(EDGES)
    assert all(n == 1 for n, _ in initial.values()) and not b.mask.any()
    before = b.credit + b.debit

    def turn(u):
        lab.command([ids[u]])
        v = lab.names[int(b.near[ids[u], int(b.words(ids[u])[-1])])]
        if v not in WORK:
            lab.park(v)
        return v

    def mark():
        for u in R["PROBES"]:
            lab.funds(u, 3)
            for _ in range(3):
                turn(u)

    def window(count):
        for _ in range(count):
            u = R["FAR"]
            lab.funds(u, 1)
            while u in WORK:
                u = turn(u)
            mark()

    window(386)
    assert all(b.stock[i] <= 1 for i in range(b.a.sink))
    lab.funds(A["X"], 1)
    b.progress[1] = 0
    path = []
    for _ in range(45):
        old = b.debit.copy()
        assert lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
        ) == 0
        changed = np.flatnonzero(b.debit != old)
        assert len(changed) <= 1
        if len(changed):
            u = lab.names[int(changed[0])]
            path.append(lab.ticket(u))
            if u == A["X"]:
                lab.park(u)
            if len(path) == stop:
                break
    assert len(path) == stop
    if retire:
        lab.park(path[-1][1])
    for u in withdraw:
        assert reserve_grants and u in WORK
        lab.park(u)
    for u, k in extras.items():
        lab.funds(u, k)
    if reserve_grants:
        prefill = {u: int(b.stock[ids[u]]) for u in WORK}
        for u in WORK:
            lab.funds(u, 1)
    while any(b.stock[ids[u]] > 1 for u in WORK):
        for u in WORK:
            while b.stock[ids[u]] > 1:
                turn(u)
    assert all(b.stock[ids[u]] == 1 for u in WORK)
    mark()
    window(384)
    result = dict(prep=prep, start=initial, path=path, pages=lab.pages(before))
    if reserve_grants:
        result["before_fill"] = prefill
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for w in (5, 6, 7):
        for s in (-1, 1):
            print("Continuous", w, s, flush=True)
            bank, ids, source = A["TRAP"]["mounted"](w, s, "flight", A["X"])
            trials = {key: run(bank, ids, *args) for key, args in TEST["CASES"].items()}
            data[f"{s}/{w}"] = dict(source=source, trials=trials)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "continuous.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
