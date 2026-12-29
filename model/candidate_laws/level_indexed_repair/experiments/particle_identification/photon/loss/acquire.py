"""Price three physical shutters, release twice from 1940 and close the native detectors."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE.parent / "angular_aperture/work"
sys.path.insert(0, str(WORK))
from cadence import layout, prepare, peers, reserve, advance_reserved, words  # noqa: E402
from engine import FIELDS, Settlement, View, native  # noqa: E402

# Controller, closed receiver, open receiver.
GATES = ((422, 419, 417), (1603, 1624, 1606), (164, 189, 167))


def attempt(bank, u):
    actions = np.asarray([u], dtype=np.int32)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    status = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        actions.ctypes.data,
        1,
    )
    assert status in (0, 8)
    return status == 0


def acquire(width):
    cases, rosters = {}, {}
    for delay, a, b, g, source in product(
        (8, 20), (0, 1), (0, 1), (0, 1), ("dark", "one", "other", "pair")
    ):
        empty, loc = prepare(width, delay, False, False, False, True)
        mesh = empty.a
        stock, hand = mesh.stock.copy(), mesh.hand.copy()
        for (u, off, on), bit in zip(GATES, (a, b, g)):
            stock[loc(on)] = stock[loc(off)] = 0
            hand[loc(u)] = peers(u).index(on if bit else off)
            stock[loc(u)] += 1
        if source == "other":
            hand[loc(1940)] = peers(1940).index(1943)
        prepared = Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        assert prepared.settled and not prepared.stock[mesh.sink]
        control = words(prepared)
        funds = {}
        if source in ("one", "pair"):
            funds[loc(1940)] = 1
        if source in ("other", "pair"):
            funds[loc(layout()["funding"][delay])] = 1
        if funds:
            bank = reserve(prepared, funds)
            advance_reserved(bank, funds)
        else:
            bank = prepared
        assert bank.settled and not bank.stock[mesh.sink]
        science = words(bank)
        # One independent fresh marker from 167 to 160. Four units guarantee
        # three permitted payments even if the common gate was left empty.
        inspect = reserve(bank, {loc(167): 4})
        advance_reserved(inspect, {loc(167): 4}, limit=0)
        for _ in range(3):
            assert attempt(inspect, loc(167))
        counted = words(inspect)
        # The same funded work comparison for all sources and all three gates.
        task = reserve(bank, {loc(160): 1, loc(185): 1})
        advance_reserved(task, {loc(160): 1}, limit=0)
        attempt(task, loc(160))
        attempt(task, loc(167))
        advance_reserved(task, {loc(185): 1}, limit=0)
        assert attempt(task, loc(185))
        closed = words(task)
        cases[f"{delay}/{a}{b}{g}/{source}"] = dict(
            control=control, science=science, counted=counted, closed=closed
        )
        for w in (control, science, counted, closed):
            for u in w:
                rosters.setdefault(u, peers(int(u)))
    return dict(cases=cases, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both physical collars reproduced 64 matched shutter and source settings.")
