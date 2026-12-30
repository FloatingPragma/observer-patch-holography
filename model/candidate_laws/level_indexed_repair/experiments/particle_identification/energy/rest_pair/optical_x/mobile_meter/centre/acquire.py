"""Replay the released flight and commission two independent local receivers."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rig.py"))
A = run_path(str(HERE.parent / "acquire.py"))


def instrument(parent, roster):
    """Allocate extra space only where this copy can write."""
    return A["Lab"](A["clone"](parent.b, parent.ids, roster=roster), parent.ids)


def assay(parent, mode, u, k):
    lab = instrument(parent, R["SITES"])
    b, ids = lab.b, lab.ids
    before = b.credit + b.debit
    if k < 0 or mode == "replace":
        lab.park(u)
    if mode == "replace":
        lab.funds(u, 1)
    if k > 0:
        lab.funds(u, k)
    workers = tuple(ids[w] for w in R["WORK"])
    for w in R["WORK"]:
        lab.funds(w, 1)
    while any(b.stock[i] > 1 for i in workers):
        for i in workers:
            lab.command([i] * (int(b.stock[i]) - 1))
    assert all(b.stock[i] == 1 for i in workers)
    warm = lab.pages(before)
    before = b.credit + b.debit
    for _ in range(R["FRAMES"]):
        lab.funds(R["FAR"], 1)
        i = ids[R["FAR"]]
        while i in workers:
            lab.command([i])
            i = int(b.near[i, int(b.words(i)[-1])])
        for payer in R["PROBES"]:
            lab.funds(payer, 3)
            lab.command([ids[payer]] * 3)
    return [warm, lab.pages(before)]


def expose(lab, n):
    return {tag: assay(lab, tag, v, k) for tag, v, k in R["menu"](n)}


def campaign(width, sense, measure=expose):
    b, ids, source = A["TRAP"]["mounted"](width, sense, "flight", A["X"])
    assert R["SITES"] <= set(ids)
    lab = A["Lab"](A["clone"](b, ids), ids)
    b = lab.b
    assert not b.mask.any()
    setup = []
    for u, v in zip(A["GUIDE"], (*A["GUIDE"][1:], A["END"]), strict=True):
        lab.face(u, v, setup)
    start = lab.price_state(R["EDGES"])
    assert all(n == 1 for n, _ in start.values())
    assert all(b.stock[i] <= 1 for i in range(b.a.sink))
    for u, sides in R["EDGES"].items():
        assert tuple(lab.names[v] for v in b.near[ids[u]]) == sides
        for v in sides:
            assert b.priority[ids[v], R["inlet"](u, v, width) - 3] == ids[u]
    lab.funds(A["X"], 1)
    b.progress[1] = 0
    path, cuts = [], {}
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
            n = len(path)
            if n >= 7:
                cuts[str(n)] = measure(lab, n)
            if u == A["Y"]:
                lab.park(A["END"])
        if b.settled:
            break
    assert b.settled and len(path) == 10
    return dict(source=source, prep=setup, start=start, path=path, cuts=cuts)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    cases = {}
    for width in (5, 6, 7):
        for sense in (-1, 1):
            print("Two-face reader", width, sense, flush=True)
            cases[f"{sense}/{width}"] = campaign(width, sense)
    target = HERE / "books.json.gz"
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Both receivers and both circulation senses reproduced.")
