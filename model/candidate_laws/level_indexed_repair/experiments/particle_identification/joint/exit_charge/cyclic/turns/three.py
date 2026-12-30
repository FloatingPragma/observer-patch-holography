"""An external three-clock controller. Only the native service issues payments."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "release.py"))
from engine import FIELDS, Settlement, View, native, prepare  # noqa: E402

PLAN = (HERE / "THREE_PLAN.md").read_text(encoding="utf-8")
BASE = [""] + PLAN.split("```text\n")[1].splitlines()[0].split()
# Ring workers in cyclic order. Each arm lists its exit, end receiver and pilot.
LAYOUT = (
    ((0, 65, 70, 67, 4, 7), ((0, 96, 129), (1, 135, 132), (2, 130, 153), (5, 25, 12))),
    ((9, 14, 11, 164, 167, 160), ((0, 55, 52), (1, 50, 61), (2, 21, 22), (4, 185, 172))),
    ((104, 111, 106, 333, 334, 329), ((0, 150, 149), (1, 147, 156), (2, 116, 119), (4, 346, 341))),
)
CONTROLS = (38, 97, 92)


def build(opposite=False, *, level=2, layout=LAYOUT, counters=(38, 77)):
    mesh = prepare(level, placement=1, stock=1)
    near = mesh.near.tolist()
    hand, stock = np.zeros_like(mesh.hand), np.zeros_like(mesh.stock)
    controls = counters if opposite else CONTROLS
    indices = (0, 3) if opposite else (0, 1, 2)
    pilots = list(controls)
    rims, workers = [], []
    for ring, paths in layout:
        workers.extend(ring)
        rim = []
        for i, u in enumerate(ring):
            d = near[u].index(ring[i-1])
            assert near[u][(d+1) % 3] == ring[(i+1) % 6]
            hand[u] = d
            rim.append(near[u][(d+2) % 3])
        rims.append(rim)
        for i, v, p in paths:
            hand[rim[i]] = near[rim[i]].index(v)
            assert v in near[p]
            pilots.append(p)
    targets = {rims[0][i] for i in indices}
    assert all(rims[0][i] in near[u] for i, u in zip(indices, controls, strict=True))
    stock[workers+pilots] = 1
    mesh = replace(mesh, hand=hand, stock=stock, mask=np.zeros_like(mesh.mask))
    used = workers + sum(rims, []) + pilots
    occupied = set(used)
    for p in pilots:
        assert set(near[p]) & occupied == set(near[p]) & targets
        occupied.update(near[p])
    assert len(occupied) == len(used)+3*len(pilots)-len(controls)
    assert mesh.sink not in occupied
    roster = {u: [near[u], mesh.priority[u].tolist(), int(hand[u])] for u in occupied}
    data = dict(layout=layout, rims=rims, pilots=controls, roster=roster)
    return mesh, data


def run(mesh, data, word, swap, offsets=None):
    assert (offsets is None) == (len(data["pilots"]) == 3)
    bank = Settlement(mesh).advance()
    assert bank.settled and not (bank.debit + bank.credit).any()
    capacity = np.full(mesh.sink+1, 2048, dtype=np.int64)
    capacity[list(data["roster"])] = 16384
    bank.start = np.r_[np.int64(0), capacity.cumsum()]
    bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
    bank.front = np.zeros((2, 16384), dtype=np.int64)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    service = native().advance
    totals, stops = [0, 0], []

    def pay(u, exits, amount=1):
        bank.stock[u] += amount
        totals[0] += amount
        bank.progress[1] = 0
        err = service(ctypes.byref(view), mesh.sink, mesh.bea, bank.front.shape[1], 0, -1)
        assert not err and bank.settled and bank.stock[exits].sum() == amount
        bank.stock[exits] = 0
        totals[1] += amount

    def grant(j, digits):
        for d in digits:
            pay(data["layout"][j][0][int(d)], data["rims"][j])

    def stop(j, digits):
        ring, rim = data["layout"][j][0], data["rims"][j]

        def out(i):
            last = next(x for x in reversed(bank.words(ring[i])) if x < 3)
            return mesh.near[ring[i], last] == rim[i]

        for n in range(1, 41):
            grant(j, digits)
            if all(out(i) for i in (0, 1, 3)):
                stops.append(n)
                return
        raise AssertionError("Missing stopped report")

    def mark(pilots):
        for u in pilots:
            pay(u, mesh.near[u], 3)

    def pulses():
        ring, rim = data["layout"][0][0], data["rims"][0]
        indices = (0, 1, 2) if offsets is None else (0, 3)
        start = {i: len(bank.words(rim[i])) for i in indices}
        mark(data["pilots"])
        for d in ("012345" if offsets is None else "301542"):
            pay(ring[int(d)], rim)
            mark(data["pilots"])
        q = {}
        for i in indices:
            page = bank.words(rim[i])[start[i]:].tolist()
            worker = 3 + mesh.priority[rim[i]].tolist().index(ring[i])
            assert len(page) == 8 and page.count(worker) == 1
            q[i] = page.index(worker)
        if offsets is not None:
            s, t = q[0]+offsets[0], q[3]-1+offsets[1]
            return "U"*((s+t) % 3) + "V"*((s-t) % 3)
        return "U"*((2-q[2]) % 3) + "V"*((2-q[0]-q[1]) % 3)

    for _ in range(3):
        stop(0, "2")
    grant(1, "02234")
    grant(2, "022345")
    for letter in word:
        if letter == "A":
            stop(0, "2")
        else:
            instruction = pulses()
            stop(0, "5")
            for c in instruction[::-1] if swap else instruction:
                for j in (1, 2):
                    for digits in LAB["GROUPS"][c]:
                        stop(j, digits)

    for j, (ring, paths) in enumerate(data["layout"]):
        rim = data["rims"][j]
        assert all(not len(bank.words(v)) for _, v, _ in paths)
        active = [rim[i] for i, _, _ in paths]
        assert not bank.stock[active].any()
        bank.stock[active] = 1
        totals[0] += len(active)
        ports = [v for _, v, _ in paths] + [u for u in rim if u not in active]
        pilots = [p for _, _, p in paths]
        mark(pilots)
        for i in ("103245" if j else "012345"):
            pay(ring[int(i)], ports)
            mark(pilots)
    assert int(mesh.stock.sum()) + totals[0] == int(bank.stock.sum()) + totals[1]
    books = {int(u): bank.words(u).tobytes().hex()
             for u in np.flatnonzero(bank.credit + bank.debit)}
    assert set(books) <= data["roster"].keys()
    return dict(books=books, stops=stops)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    mesh, data = build()
    for tag in ("forward", "reverse"):
        trials = [""] + [p+c for p in BASE for c in "AB"] + ["ABBABAAB", "BAABABBA"]
        data[tag] = {w: run(mesh, data, w, tag == "reverse") for w in trials}
        print(tag, len(data[tag]), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "three.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Three chambers reproduced on a complete Level 2 sphere.")
