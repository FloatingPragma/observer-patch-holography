"""Fund four jobs on matched inquiries, then release an exterior echo."""

import ctypes
from dataclasses import replace
from functools import cache
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parents[1] / "free_release" / "acquire.py"))
LAB = F["REG"]["RIG"]["LAB"]
D = run_path(str(HERE / "read.py"))
N, W, P, Z = CREW = D["CREW"]
X, Y, BUYERS = D["X"], D["Y"], D["BUYERS"]


@cache
def mount(width, sense, flip):
    raw, names, _ = F["OPT"]["DRIVE"]["mount"](width, sense, "flight", "V-first")
    a, ids = F["REG"]["register"](raw, names, readers=(Y, X))
    priority = a.priority.copy()
    if flip:
        priority = priority[:, ::-1].copy()
    hand, stock = np.zeros_like(a.hand), np.zeros_like(a.stock)
    for u, k in D["DOORS"].items():
        hand[ids[u]] = k
        stock[ids[u]] = 1
    assert not a.mask.any()
    return replace(a, priority=priority, hand=hand, stock=stock, sources=[]), ids


def prepare(width, sense, flip, order, control):
    a, ids = mount(width, sense, flip)
    b = F["Settlement"](a).advance()
    # Bounded storage for both probes, including every register reachable here.
    b = LAB["clone"](b, ids, space=128, roster=ids)
    lab = LAB["Lab"](b, ids)
    deposits = []
    for j, letter in enumerate(order):
        u = CREW["NWPZ".index(letter)]
        lab.funds(u, 1)
        while u in CREW:
            lab.command([ids[u]])
            u = lab.ticket(u)[1]
        assert u in BUYERS
        if j < 4:
            deposits.append(u)
        else:
            lab.park(u)
    assert len(set(deposits)) == 4
    for buyer in BUYERS:
        n = D["jobs"](buyer, deposits, control)
        if buyer in deposits and not n:
            lab.park(buyer)
        elif n:
            lab.funds(buyer, n - int(buyer in deposits))
            for _ in range(n):
                i = ids[buyer]
                target = int(b.near[i, b.hand[i]])
                lab.command([i])
                if target != a.sink:
                    lab.park(lab.names[target])
    assert np.array_equal(b.stock[:-1], a.stock[:-1])
    assert not b.credit[0] and not b.debit[0] and not b.debit[a.bea]
    assert b.credit[a.bea] == int(control == "restore" and BUYERS[-1] in deposits)
    return b, ids


def release(prepared, pulse, sense, chart):
    base, ids = prepared
    b = LAB["clone"](base, ids, space=128, roster=ids)
    b.front = np.pad(b.front, ((0, 0), (0, 128)))
    lab = LAB["Lab"](b, ids)
    lab.funds(Y, pulse)
    b.progress[1] = 0
    assert (
        lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], sense < 0, -1
        )
        == 0
    )
    assert b.settled and b.stock[:-1].max() <= 1
    words, xmarks, retired = F["capture"](b, chart)
    return dict(
        books=words, x=xmarks, y=b.front[0, : b.credit[0]].tolist(), out=retired
    )


def run(width, sense):
    previous = None
    charts, data = [{}, {}], {}
    for name, order, control, flip, pulse in D["trials"]():
        # Cache only the current preparation. Each pulse starts with a fresh copy.
        key = order, control, flip
        if key != previous:
            prepared = prepare(width, sense, flip, order, control)
            previous = key
        data[name] = release(prepared, pulse, sense, charts[flip])
    print(width, sense, len(data), "releases", flush=True)
    return dict(charts=charts, data=data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes only a new archive.")
    results = [run(*m) for m in F["MOUNTS"]]
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "echoes.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
