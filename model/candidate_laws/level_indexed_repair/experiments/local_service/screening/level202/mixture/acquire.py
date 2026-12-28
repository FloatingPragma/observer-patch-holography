"""Admit both alternative sources before either pays; collect both gates' full local records."""

import argparse
from array import array
import ctypes
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from forecast import GATES, calibration

LAW = HERE.parents[4]
sys.path.insert(0, str(LAW / "observer_trials"))
from reacquire import field_and_flight
from current_mount import measured_edges
from continuation import advance_reserved, reserve
from engine import native, View, FIELDS

MIXTURE = {7: 15182, 18: 1848}


def measure(parent, ids, order):
    bank = reserve(parent, MIXTURE)
    advance_reserved(bank, MIXTURE, limit=0)
    hand = bank.hand.tolist()
    near = bank.near.tolist()
    actions = array("i")
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))

    def submit():
        if actions:
            status = native().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                actions.buffer_info()[0],
                len(actions),
            )
            assert status == 0
            del actions[:]

    for donor in order:
        for _ in range(MIXTURE[donor]):
            u = donor
            while u not in GATES and u != bank.a.sink:
                side = hand[u]
                actions.append(u)
                hand[u] = (side + 1) % 3
                u = near[u][side]
                if len(actions) == 65536:
                    submit()
        submit()
    assert bank.hand.tolist() == hand and all(
        bank.stock[u] == 1 for u in ids if u not in GATES
    )
    start = parent.credit + parent.debit
    rows = []
    books = {}
    selected = set(GATES).union(*(near[h] for h in GATES))
    for u in ids:
        local = bank.words(u)[start[u] :]
        rows.append(np.bincount(local & 7, minlength=6).tolist())
        if u in selected:
            books[str(u)] = local.tobytes().hex()
    return dict(
        paymentOrder=order,
        counts=rows,
        gateNeighbourBooks=books,
        endCredits=bank.credit[list(GATES)].tolist(),
        terminalCollectorIncrease=int(
            bank.stock[bank.a.sink] - parent.stock[parent.a.sink]
        ),
    )


def run():
    ids, edges, *_, prior = calibration()
    parent = field_and_flight()
    assert parent.fingerprint() == prior["parent"]["postflight"]
    assert measured_edges(parent.a, parent)[:2] == (ids, edges)
    assert all(parent.stock[i] == 1 for i in ids)
    results = [measure(parent, ids, list(order)) for order in ((7, 18), (18, 7))]
    return dict(
        parent=parent.fingerprint(),
        funding=MIXTURE,
        startCredits=parent.credit[list(GATES)].tolist(),
        witnessOpeningCredit=int(parent.credit[19]),
        trials=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    data = run()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "mixture.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Two simultaneous-funding preparations reproduce both gate books.")
