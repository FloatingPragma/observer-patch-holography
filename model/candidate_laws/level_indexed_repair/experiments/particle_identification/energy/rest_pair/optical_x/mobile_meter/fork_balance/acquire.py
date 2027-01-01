"""Catch the optical input on either side of each of N's three possible payments."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ASSAY = run_path(str(HERE.parent / "single_redemption/acquire.py"))
OPTICAL = ASSAY["OLD"]
CHART = ASSAY["G"]
W, N, P = CHART["GUIDE"][6:9]
Z = ASSAY["Z"]


def catch(width, sense, exit_site, occupied, stop_numbers=(7, 8), *, register=None):
    origin = CHART["X"]
    bank, ids, source = OPTICAL["TRAP"]["mounted"](
        width, sense, "flight", origin, register=register
    )
    if register is not None:
        # Reserve mark slots for the later guide and commissioning payments.
        bank.front = np.pad(bank.front, ((0, 0), (0, 128)))
    lab = OPTICAL["Lab"](OPTICAL["clone"](bank, ids), ids)
    bank = lab.b
    preparation = []
    route = (*CHART["GUIDE"][:8], exit_site)
    for u, v in zip(route, route[1:]):
        lab.face(u, v, preparation)
    if bank.stock[ids[exit_site]] == 0:
        lab.funds(exit_site, 1)
        preparation.append(["fill", exit_site])
    assert all(bank.stock[i] <= 1 for i in range(bank.a.sink))
    assert bank.stock[ids[exit_site]] == bank.stock[ids[origin]] == 1
    if not occupied:
        lab.park(origin)
    lab.funds(origin, 1)
    bank.progress[1] = 0
    tickets, cuts = [], []
    for _ in range(45):
        if bank.settled or len(tickets) == 8:
            break
        old = bank.debit.copy()
        assert (
            lab.engine.advance(
                ctypes.byref(lab.view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                0,
                1,
            )
            == 0
        )
        changed = np.flatnonzero(bank.debit != old)
        assert len(changed) <= 1
        if len(changed):
            ticket = lab.ticket(lab.names[int(changed[0])])
            tickets.append(ticket)
            if ticket[0] == origin:
                lab.park(origin)
            if len(tickets) in stop_numbers:
                assert bank.stock[ids[ticket[1]]] == 2 and bank.stock[ids[origin]] == 0
                assert np.count_nonzero(bank.stock[: bank.a.sink] > 1) == 1
                cuts.append(lab.copy())
    pairs = [ticket[:2] for ticket in tickets]
    assert pairs == ([list(pair) for pair in zip(route, route[1:])] if occupied else [])
    if not occupied:
        assert bank.settled
    return dict(source=source, preparation=preparation, tickets=tickets), cuts


def run():
    archive = {}
    for width, sense in ((5, 1), (6, -1)):
        for label, site in (("W", W), ("P", P), ("Z", Z)):
            print(width, sense, label, flush=True)
            empty, _ = catch(width, sense, site, False)
            record, (before, after) = catch(width, sense, site, True)
            assert empty["preparation"] == record["preparation"]
            archive[f"{width}/{sense}/{label}"] = dict(
                flight=record,
                empty=empty,
                before=ASSAY["course"](before, N),
                after=ASSAY["course"](after, site),
            )
    return archive


def first_w():
    captures = {}
    for width, sense in ((5, 1), (6, -1)):
        flight, (early,) = catch(width, sense, P, True, stop_numbers=(6,))
        captures[f"{width}/{sense}"] = dict(
            tickets=flight["tickets"], stop=ASSAY["course"](early, W)
        )
    return captures


if __name__ == "__main__":
    assert __debug__
    args = set(sys.argv[1:])
    assert args <= {"--record", "--first-w"}
    jobs = [("first-w.json.gz", first_w)]
    if "--first-w" not in args:
        jobs.insert(0, ("forks.json.gz", run))
    for filename, experiment in jobs:
        data = json.dumps(experiment(), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if "--record" in args and not path.exists():
            path.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
