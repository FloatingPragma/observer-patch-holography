"""Native service with a receiver's command and two prearranged responses."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
import sys
from dataclasses import replace
from functools import cache
from itertools import pairwise
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE.parent / "acquire.py"))
P, A, Q, LAB = (H[k] for k in ("P", "A", "Q", "LAB"))
W = run_path(str(HERE / "wires.py"))
J, D, X, Y, U, V, ACK, SHORT, LONG = (
    W[k] for k in ("J", "D", "X", "Y", "U", "V", "ACK", "SHORT", "LONG")
)


@cache
def mount(width, sense, protected=True, connected=True):
    a, ids, cells, chart, parent, j = P["L"]["layout"](width, sense)
    c = cells[2]
    assert (j, c["x"], c["y"], c["u"], c["v"]) == (J, X, Y, U, V)
    hand, stock, mask = a.hand.copy(), a.stock.copy(), a.mask.copy()
    for route in (ACK, LONG, SHORT):
        for u, v in pairwise(route):
            if u in (J, ACK[1], D):
                continue
            assert stock[ids[u]] == int(u in (SHORT[1], LONG[-2]))
            hand[ids[u]] = A["doors"](a, ids, u).index(v)
            stock[ids[u]] = 1
    assert A["doors"](a, ids, D) == (ACK[-2], SHORT[1], LONG[1])
    for u, v in ((D, LONG[1]), (X, U), (Y, V)):
        hand[ids[u]] = A["doors"](a, ids, u).index(v)
        stock[ids[u]] = 0
    if not connected:
        stock[ids[ACK[2]]] = 0
    if protected:
        for k in P["D"]["template"]():
            i = ids[c[k]]
            mask[i] = {3: 15, 5: 23, 7: 31}[int(mask[i])]
    op = replace(a, hand=hand, stock=stock, mask=mask)
    quiet = A["Settlement"](op).advance()
    assert quiet.settled and not quiet.credit.any()
    return quiet, ids, cells


def prefix(mounted, config, turn, reverse, early):
    quiet, ids, cells = mounted
    b = P["prepare"](quiet, ids, cells, config, turn)
    lab = LAB["Lab"](b, ids)
    for key in ("k1", "c0"):
        lab.park(cells[2][key])
    for k, c in enumerate(cells[:2]):
        lab.funds(c["uv"[(early >> k) & 1]], 2)
    b.progress[1] = 0
    tick(lab, reverse, -1)
    assert b.settled and b.credit[ids[J]] == 2
    return b


def tick(lab, reverse, limit):
    b = lab.b
    assert (
        lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, limit
        )
        == 0
    )


def question(b, ids, short, reverse):
    b = LAB["DRV"]["fork"](b)
    lab = LAB["Lab"](b, ids)
    assert b.credit[ids[D]] == 1 and b.debit[ids[D]] == 0
    count = 3 if short else 1
    lab.funds(D, count)
    lab.command([ids[D]] * count)
    lab.park(D)
    b.progress[1] = 0
    parked = set()
    launched = set()
    steps = 0
    while not b.settled:
        tick(lab, reverse, 1)
        steps += 1
        assert steps < 160
        for u in (LONG[2], LONG[-2]):
            if u not in parked and b.debit[ids[u]]:
                lab.park(u)
                parked.add(u)
        for u, n in ((X, 5), (Y, 4)):
            if u not in launched and b.credit[ids[u]]:
                assert b.credit[ids[u]] == 1
                lab.funds(u, n)
                lab.command([ids[u]] * n)
                launched.add(u)
    assert launched == ({X, Y} if short else {Y})
    assert parked == {LONG[2], LONG[-2]}
    assert b.credit.sum() == b.debit.sum()
    return b


def acquire(width, sense):
    layout = mount(width, sense)
    quiet, ids, cells = layout
    physical = {i: h for h, i in ids.items()}
    chart = {}

    def snapshot(b):
        words = {}
        assert b.credit[0] == b.credit[b.a.bea] == 0
        for i in np.flatnonzero(b.debit + b.credit):
            u = physical[i]
            if u not in chart:
                chart[u] = [
                    [physical.get(int(v), -1) for v in row[i]]
                    for row in (b.a.near, b.a.priority)
                ]
            words[u] = b.words(i).tobytes().hex()
        return words

    trials = {}
    for tag, config, turn in Q["programs"]():
        results = {}
        for reverse in (False, True):
            for early in range(4):
                b = prefix(layout, config, turn, reverse, early)
                for short in (True, False):
                    shot = question(b, ids, short, reverse)
                    k = str(early + (0 if short else 4))
                    frame = snapshot(shot)
                    assert results.setdefault(k, frame) == frame
            # The same commands with a shared set of labels, then the open circuit.
            b = prefix(mount(width, sense, False), config, turn, reverse, 0)
            for short in (True, False):
                shot = question(b, ids, short, reverse)
                k = "shared" + ("Z" if short else "M")
                frame = snapshot(shot)
                assert results.setdefault(k, frame) == frame
            b = prefix(mount(width, sense, True, False), config, turn, reverse, 0)
            assert b.credit[ids[D]] == 0
            frame = snapshot(b)
            assert results.setdefault("cut", frame) == frame
        trials[tag] = results
        if len(trials) % 16 == 0:
            print(width, sense, len(trials), flush=True)
    return dict(mount=[width, sense], cells=cells, chart=chart, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates new archives.")
    for width, sense in A["MOUNTS"][1:]:
        raw = json.dumps(
            acquire(width, sense), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / f"books{width}.json.gz"
        if sys.argv[1:]:
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(width, sha256(raw).hexdigest(), flush=True)
