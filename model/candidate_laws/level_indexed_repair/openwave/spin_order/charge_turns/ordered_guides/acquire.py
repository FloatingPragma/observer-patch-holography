"""One funded release selects either composition on the same commissioned guide."""

import ctypes
from dataclasses import replace
import gzip, json, sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import Settlement, native, View, FIELDS
from continuation import advance_reserved, reserve
from opening import prepare

L = run_path(str(HERE / "layout.py"))


def acquisition(level):
    base = prepare(level, stock=1)
    d = L["design"](level, base)
    _, A, B = L["geometry"](level)
    chart = {}
    shots = {}
    for shape, key in (("short", "p"), ("detour", "p_alt")):
        p, q = d[key], d["q"]
        arms = [p + [A[h] for h in q[1:]], q + [B[h] for h in p[1:]]]
        jobs = {u: v for route in arms for u, v in zip(route[1:], route[2:])}
        inlet, x, w, closer = (d[k] for k in ("source", "x", "witness", "closer"))
        t = arms[0][-1]
        jobs.update({inlet: x, x: arms[0][1], t: w, closer: w})
        stock = np.zeros_like(base.stock)
        hand = np.zeros_like(base.hand)
        for u, v in jobs.items():
            for s in (0, 1):
                i = 2 * u + s
                stock[i] = 1
                hand[i] = base.near[i].tolist().index(2 * v + (1 - s))
        for arm, route in enumerate(arms):
            for lane in (0, 1):
                src = 2 * inlet + 1 - lane
                pilot = 2 * x + lane
                for mode in ("flight", "marked", "stopped", "dark"):
                    ready = hand.copy()
                    ready[pilot] = (
                        base.near[pilot].tolist().index(2 * route[1] + 1 - lane)
                    )
                    ink = np.zeros_like(base.mask)
                    counts = stock.copy()
                    if mode == "marked":
                        ink[2 * p[-1] : 2 * p[-1] + 2] = 4
                    if mode == "stopped":
                        counts[2 * route[1] + 1 - lane] = 0
                    cold = Settlement(
                        replace(base, stock=counts, hand=ready, mask=ink)
                    ).advance()
                    assert not (cold.credit + cold.debit).any()
                    closers = [2 * closer, 2 * closer + 1]
                    b = reserve(cold, [src, *closers])
                    if mode != "dark":
                        advance_reserved(b, [src])
                    assert b.settled
                    advance_reserved(b, closers, limit=0)
                    tasks = np.array(closers, dtype=np.int32)
                    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
                    assert (
                        native().mounted(
                            ctypes.byref(view),
                            b.a.sink,
                            b.a.bea,
                            b.front.shape[1],
                            tasks.ctypes.data,
                            2,
                        )
                        == 0
                    )
                    words = {}
                    for u in map(int, np.flatnonzero(b.credit + b.debit)):
                        words[u] = b.words(u).tobytes().hex()
                        chart[u] = [b.near[u].tolist(), b.priority[u].tolist()]
                    shots[f"{shape}/{arm}/{lane}/{mode}"] = words
    return dict(layout=d, roster=chart, trials=shots)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    records = {l: acquisition(l) for l in (1, 2, 3)}
    raw = json.dumps(records, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced both composed routes, two starting lanes and controls on three complete spheres."
    )
