"""Obtain the paid books and passive marks on separate bounded ordinary releases."""
import ctypes
from copy import copy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "design.py"))
A = run_path(str(D["BILLS"] / "acquire.py"))
DEVICE, RIG = A["B"], A["A"]["RIG"]
N, W, P, Z = CREW = D["CREW"]
BUYERS = D["BUYERS"]


def launch(label, pair, flipped):
    x, y = pair

    def register(mesh, ids):
        opening, mapped = A["A"]["register"](mesh, ids, readers=pair)
        if flipped:
            priority = opening.priority.copy()
            priority[[0, mapped[y]]] = priority[[0, mapped[y]], ::-1]
            opening = replace(opening, priority=priority)
        return opening, mapped

    width, sense = map(int, label.split("/"))
    flight, (cut,) = RIG["FORK"]["catch"](
        width, sense, P, True, stop_numbers=(7,), register=register)
    base, setup = RIG["commissioned"](cut, N)
    previous = D["R"]["LAB"]["read"]("books.json.gz")[label]
    if flipped:
        for op, ticket in flight["preparation"] + setup["prep"]:
            if op == "turn" and ticket[1] in pair:
                ticket[3] = 8-ticket[3]
        for ticket in flight["tickets"]:
            if ticket[1] in pair:
                ticket[3] = 8-ticket[3]
    assert json.loads(json.dumps(flight)) == previous["flight"]
    assert json.loads(json.dumps(setup)) == previous["preparation"]
    assert not base.b.mask.any() and base.b.stock[:-1].max() == 1
    return base


def fork(base, capacity):
    # Keep the immutable address maps and reserve fresh book space.
    b = DEVICE["DRV"]["fork"](base.b)
    used = b.credit + b.debit
    b.start = np.r_[np.int64(0), np.cumsum(used + capacity)]
    b.tape = np.zeros(int(b.start[-1]), dtype=np.uint8)
    for i in np.flatnonzero(used):
        b.tape[b.start[i]:b.start[i]+used[i]] = base.b.words(i)
    b.front = np.pad(b.front, ((0, 0), (0, capacity)))
    app = copy(base)
    app.b = b
    app.view = DEVICE["DRV"]["View"](*(getattr(b, f).ctypes.data
                                      for f in DEVICE["DRV"]["FIELDS"]))
    return app


def prepare(base, order, s, buy):
    app = fork(base, 256)
    b, ids = app.b, app.ids
    old = b.credit + b.debit

    def grant(letter, retain=False):
        v = CREW["NWPZ".index(letter)]
        app.funds(v, 1)
        while v in CREW:
            i = ids[v]
            assert b.stock[i] == 2
            app.command([i])
            v = app.names[int(b.near[i, (int(b.hand[i])-1) % 3])]
        assert v in BUYERS
        if not retain:
            app.park(v)

    grant("W")
    for k in D["command"](s):
        grant(k)
    assert b.credit[ids[N]] == 16
    for k in order[:4]:
        grant(k, True)
    saved = [int(b.stock[ids[v]]) - 1 for v in BUYERS]
    assert sum(saved) == 4 and set(saved) == {0, 1}
    requests = []
    if buy:
        for v in sorted(BUYERS):
            i = ids[v]
            if b.stock[i] == 1:
                requests.append(v)
                app.funds(v, 1)
            k = int(b.hand[i])
            for d in range(3):
                if d == 1:
                    app.funds(v, 2)
                app.command([i])
                recipient = int(b.near[i, (k+d) % 3])
                if recipient != b.a.sink:
                    app.park(app.names[recipient])
            assert b.hand[i] == k and b.stock[i] == 1
    for k in order[4:]:
        grant(k)
    assert b.credit[ids[N]] == 21
    assert (b.stock[:-1] > 1).sum() == (0 if buy else 4)
    return app, D["code"](saved), dict(words=app.pages(old), requests=requests)


def release(parent, pair, key, power, reverse):
    app = fork(parent, 192)
    b = app.b
    old = b.credit + b.debit
    for j in key:
        app.funds(BUYERS[int(j)-1], 1)
    app.funds(pair[0], power)
    assert b.progress[0] % 2 == 0
    b.progress[1] = 0
    assert app.engine.advance(ctypes.byref(app.view), b.a.sink, b.a.bea,
                              b.front.shape[1], int(reverse), -1) == 0
    assert b.progress[1] == 2 and b.stock[:-1].max() == 1
    marks = [b.front[j, :b.credit[i]].tolist() for j, i in enumerate((0, b.a.bea))]
    return dict(words=app.pages(old), marks=marks)


def acquire(label, pair, flipped):
    base = launch(label, pair, flipped)
    runs = {}
    sites = set(CREW + BUYERS + pair)
    for a, b in D["M"]["REPLIES"]:
        for index, order in enumerate(A["ORDERS"]):
            for buy in (True, False):
                parent, paid, data = prepare(base, order, (a, b), buy)
                sites.update(map(int, data["words"]))
                if not buy:
                    trials = {"kept": ("", 11)}
                else:
                    trials = {v: (v, 11) for v in (D["GRID"] if not index else [paid])}
                    trials.update(spent=("", 11), ten=(paid, 10))
                data["free"] = {}
                for key, (refunds, budget) in trials.items():
                    trial = release(parent, pair, refunds, budget, label == "6/-1")
                    sites.update(map(int, trial["words"]))
                    data["free"][key] = trial
                runs[f"{a}{b}-{index}-{int(buy)}"] = data
    graph = {str(u): [[base.names.get(int(i)) if i != base.b.a.sink else None
                       for i in side[base.ids[u]]] for side in (base.b.near, base.b.priority)]
             for u in sites}
    initial = [base.b.words(base.ids[u]).tolist() for u in pair]
    return dict(graph=graph, start=base.price_state(sites), initial=initial, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates only a missing archive.")
    data = {}
    for label in D["LABELS"]:
        for x, y in D["PAIRS"]:
            for flip in (0, 1):
                key = f"{label}-{x}-{flip}"
                data[key] = acquire(label, (x, y), flip)
                print(key, len(data[key]["graph"]), flush=True)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "returns.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
