"""Buy delayed local challenges after the two original optical settings."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
NATIVE = BASE["NATIVE"]
X = BASE["X"]
Y, MOTOR = 32676876, 32676879
INLETS = {2: 32670726, 4: 32670748}
STEM, RELAY = 32670725, 32676866
WAITS = (0, 1, 2, 4, 7)


def instrument(mesh, ids):
    hand, mask = mesh.hand.copy(), mesh.mask.copy()
    for mark, u in INLETS.items():
        i = ids[u]
        assert mesh.stock[i] == 1 and mask[i] == 0
        hand[i] = list(mesh.near[i]).index(ids[STEM])
        mask[i] = mark
    for u, v in ((STEM, RELAY), (RELAY, X), (X, Y)):
        assert mesh.near[ids[u], hand[ids[u]]] == ids[v]
    assert mesh.stock[ids[MOTOR]] == mask[ids[MOTOR]] == 0
    assert ids[Y] in mesh.near[ids[MOTOR]]
    return replace(mesh, hand=hand, mask=mask)


def view(bank):
    return NATIVE["View"](*(getattr(bank, field).ctypes.data for field in NATIVE["FIELDS"]))


def visit(bank, v):
    code = NATIVE["native"]().advance(ctypes.byref(v), bank.a.sink, bank.a.bea,
                                     bank.front.shape[1], 0, 1)
    if code:
        raise RuntimeError(f"Native half-service exceeded journal capacity ({code})")


def tick(bank, ids, names):
    motor = ids[MOTOR]
    old = bank.credit + bank.debit
    before = int(bank.debit[motor])
    bank.stock[motor] += 3
    bank.progress[1] = 0
    v = view(bank)
    while int(bank.debit[motor]) == before:
        visit(bank, v)
    assert int(bank.debit[motor]) - before == 3
    retired = {}
    for tap in bank.near[motor]:
        i = int(tap)
        assert i != bank.a.sink and bank.stock[i] >= 1
        bank.stock[i] -= 1
        bank.stock[bank.a.sink] += 1
        retired[str(names[i])] = 1
    while not bank.settled:
        visit(bank, v)
    return BASE["delta"](bank, old, names), retired


def challenge(caught, ids, names, mark):
    bank = NATIVE["fork"](caught)
    old = bank.credit + bank.debit
    initial = int(bank.credit[ids[Y]])
    bank.stock[ids[INLETS[mark]]] += 1
    bank.progress[1] = 0
    v = view(bank)
    for _ in range(16):
        visit(bank, v)
        if int(bank.credit[ids[Y]]) > initial or bank.settled:
            break
    else:
        raise AssertionError("Challenge neither reached Y nor settled")
    return BASE["delta"](bank, old, names)


def gates(bank, ids, names, kind):
    d = NATIVE["fork"](bank)
    assert d.settled and d.stock[ids[X]] == 1
    before = d.credit + d.debit
    if kind in ("parked", "reloaded"):
        d.stock[ids[X]] -= 1
        d.stock[d.a.sink] += 1
    if kind == "reloaded":
        BASE["service"](d, ids, [X])
    # M starts vacant and receives the same single priming grant on every copy.
    BASE["service"](d, ids, [MOTOR])
    assert not BASE["delta"](d, before, names)
    ticks, trials = [], {}
    for n in range(max(WAITS) + 1):
        if n:
            ticks.append(tick(d, ids, names))
        if n in WAITS:
            trials[str(n)] = {str(mark): challenge(d, ids, names, mark) for mark in INLETS}
    return {"ticks": ticks, "trials": trials}


def work_prices(bank, ids, names):
    results = {}
    for xfund, park in ((0, False), (1, False), (1, True), (2, True)):
        assay = NATIVE["fork"](bank)
        if park:
            assay.stock[ids[X]] -= 1
            assay.stock[assay.a.sink] += 1
        bill = BASE["meter"](assay, ids, names, (1, xfund))
        results[f"{xfund}/{int(park)}"] = bill if xfund == 1 + park else bill[:5]
    return results


def collect(width, sense, setting):
    bank, ids, names = BASE["caught"](width, sense, 1, setting, setting, instrument)
    capture = BASE["reference_books"]()[f"{sense}/1"]
    first = capture["first"]
    caught = {str(u): bank.words(ids[u]).tobytes().hex() for u in (first, X)}
    prices = work_prices(bank, ids, names)
    groups = {kind: gates(bank, ids, names, kind) for kind in ("caught", "parked", "reloaded")}
    charts = {}
    sites = {X, Y, MOTOR, STEM, RELAY, *INLETS.values(), *(names[j] for j in bank.near[ids[MOTOR]])}
    for u in sites:
        i = ids[u]
        charts[str(u)] = [[names.get(int(v)) for v in row] for row in (bank.near[i], bank.priority[i])]
    return dict(first=first, capture=caught, prices=prices, groups=groups, charts=charts)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    result = {}
    for sense in (-1, 1):
        for setting in (3, 5):
            one = collect(3, sense, setting)
            assert one == collect(4, sense, setting)
            result[f"{sense}/{setting}"] = one
            print(f"Both collars agree, circulation {sense}, setting {setting}", flush=True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
