"""Interrupt the actual optical release or let it buy the next stopped drive."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[3] / "energy/rest_pair/optical_x/mobile_meter/acquire.py"))
X = LAB["X"]
RING = (32674305, 32676864, 32670721, 33358336, 33363969, 33360896)
RIM = (32674310, 32676871, 32670726, 33358343, 33363974, 33360903)
PILOTS = (32674307, 32676868, 32670723, 33360900)
ROUTES = {
    "A": (X, 32676876, 32670739, 32670748, 32670725, RIM[2], RING[2]),
    "B": (X, 32676876, 32676879, 32676874, 32676891, 32676884, 32676887,
          32676882, 32674317, 32674328, 32674335, 32674332, 32674309,
          33360898, RIM[5], RING[5]),
}
CREW = set(RING + PILOTS + ROUTES["A"] + ROUTES["B"])
SCOPE = CREW | {v for u in CREW for v in LAB["G"]["PEERS"](u)}


def run(parent, ids, switch, drive, mode, *, expanded=False, tail=None):
    b = LAB["clone"](parent, ids, space=2048, roster=SCOPE)
    lab = LAB["Lab"](b, ids)
    assert not b.mask.any()
    before = b.credit + b.debit
    initial = lab.price_state(CREW)
    setup = []
    # Only the second payer's stop differs. Neither setup cycles the optical catch.
    for arm in (switch, "B" if switch == "A" else "A"):
        for i, (u, v) in enumerate(zip(ROUTES[arm], ROUTES[arm][1:])):
            if arm == switch or i > 1:
                lab.face(u, v, setup)
    assert not any(job[0] == "turn" and job[1][0] == X for job in setup)
    for i, u in enumerate(RING):
        lab.face(u, RING[i-1], setup)
    for u in PILOTS:
        if not b.stock[ids[u]]:
            lab.funds(u, 1)
            setup.append(["fill", u])
    assert all(b.stock[ids[u]] == 1 for u in CREW)
    assert b.stock[:b.a.sink].max() == 1
    prep = lab.pages(before)
    graph = {str(u): [
        [lab.names.get(int(j)) for j in b.near[ids[u]]],
        [lab.names.get(int(j)) if j >= 0 else None for j in b.priority[ids[u]]],
        int(b.hand[ids[u]]),
    ] for u in SCOPE if u in ids}

    def pay(u):
        lab.command([ids[u]])
        return lab.ticket(u)[1]

    def question(i):
        u = RING[i]
        lab.funds(u, 1)
        while u in RING:
            u = pay(u)
        assert u in RIM
        lab.park(u)

    def mark():
        for u in PILOTS:
            lab.funds(u, 3)
            for _ in range(3):
                lab.park(pay(u))

    def survey(order=range(6)):
        old = b.credit + b.debit
        mark()
        for i in order:
            question(i)
            mark()
        return lab.pages(old)

    def outward(i):
        u = ids[RING[i]]
        last = next(int(d) for d in reversed(b.words(u)) if d < 3)
        return b.near[u, last] == ids[RIM[i]]

    def perform(c):
        old = b.credit + b.debit
        for cost in range(1, 41):
            question(2 if c == "A" else 5)
            if all(outward(i) for i in (0, 1, 3)):
                break
        else:
            raise AssertionError("Missing drive stop")
        return [cost, lab.pages(old), survey()]

    first = survey()
    drives = [perform(c) for c in drive]
    assert b.stock[:b.a.sink].max() == 1
    starts = {str(u): [int(b.debit[ids[u]]), int(b.credit[ids[u]])] for u in CREW}
    old = b.credit + b.debit
    if mode == "vacant":
        lab.park(X)
    lab.funds(X, 1)
    b.progress[1] = 0
    tickets = []
    inlet = ROUTES[switch][-2]
    # Let the original service choose every payer. No held door along either path.
    for _ in range(64):
        if b.settled:
            break
        previous = b.debit.copy()
        err = lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1,
        )
        assert err == 0
        changed = np.flatnonzero(previous != b.debit)
        assert len(changed) <= 1
        if not len(changed):
            continue
        u = lab.names[int(changed[0])]
        ticket = lab.ticket(u)
        tickets.append(ticket)
        v = ticket[1]
        if u == X:
            lab.park(X)
        if v == inlet and u not in RING and mode != "pass":
            lab.park(v)
            if mode in ("A", "B"):
                lab.funds(ROUTES[mode][-1], 1)
        if u in RING and v in RIM:
            lab.park(v)
    assert b.settled and b.stock[:b.a.sink].max() == 1
    flight = lab.pages(old)
    result = dict(
        initial=initial, setup=setup, prep=prep, roster=graph, first=first,
        starts=starts, tickets=tickets, flight=flight, final=survey(),
    )
    if expanded:
        result.update(drives=drives, shifted=survey((1, 2, 3, 4, 5, 0)))
        old = b.credit + b.debit
        question(3)
        question(5)
        result["extra"] = lab.pages(old)
    else:
        ((cost, command, ready),) = drives
        result.update(cost=cost, command=command, ready=ready)
    if tail is not None:
        more = [perform(c) for c in tail]
        old = b.credit + b.debit
        question(3)
        question(5)
        return result, dict(steps=more, purchase=lab.pages(old))
    return result


def experiment(expanded):
    data = {}
    for w in (5, 6):
        for sense in (1, -1):
            print("Optical release", w, sense, flush=True)
            bank, ids, source = LAB["TRAP"]["mounted"](w, sense, "flight", X)
            shots = {}
            for switch in "AB":
                drives = ["A"*i for i in range(5)] if expanded else "AB"
                modes = ("pass", "catch", switch) if expanded else ("pass", "catch", "A", "B", "vacant")
                for drive in drives:
                    for mode in modes:
                        key = f"{switch}/{drive}/{mode}"
                        shots[key] = run(bank, ids, switch, drive, mode, expanded=expanded)
            data[f"{w}/{sense}"] = dict(source=source, shots=shots)
    return dict(ring=RING, rim=RIM, pilots=PILOTS, routes=ROUTES, data=data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for expanded, name in ((False, "flights"), (True, "single")):
        raw = json.dumps(experiment(expanded), sort_keys=True, separators=(",", ":")).encode()
        file = HERE / (name + ".json.gz")
        if sys.argv[1:] and not file.exists():
            file.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
        print(name, "reproduced.")
