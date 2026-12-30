"""Trace the original surplus, reverse each departed hand and assay the pooled receipts."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
G = A["G"]
P, Y, X = G["P"], G["Y"], G["X"]
N, Z, T = [G["MAP"][G["METER"][k]] for k in ("N", "Z", "T")]
SITES, OUT = G["REMOTE"], G["OUT"]
PHASES = G["phases"]()


def free_flight(width, sense, route, mode, *, on_arrival=None):
    bank, ids, origin = A["TRAP"]["mounted"](width, sense, "flight", X)
    lab = A["Lab"](A["clone"](bank, ids), ids)
    bank = lab.b
    path = list(G["GUIDE"][:-1]) + route
    setup, first = [], set()
    for u, v in zip(path, path[1:]):
        if u not in first:
            lab.face(u, v, setup)
            first.add(u)
    endpoint = path[-1]
    if bank.stock[ids[endpoint]] == 0:
        lab.funds(endpoint, 1)
        setup.append(["fill", endpoint])
    assert bank.stock[ids[endpoint]] == 1
    if mode in ("vacant", "replacement"):
        lab.park(X)
        if mode == "replacement":
            lab.funds(X, 1)
    lab.funds(X, 1)
    bank.progress[1] = 0
    tickets = []
    before = None
    for _ in range(40):
        old = bank.debit.copy()
        assert lab.engine.advance(ctypes.byref(lab.view), bank.a.sink, bank.a.bea,
                                  bank.front.shape[1], 0, 1) == 0
        changed = np.flatnonzero(old != bank.debit)
        assert len(changed) <= 1
        if len(changed):
            t = lab.ticket(lab.names[int(changed[0])])
            tickets.append(t)
            if t[0] == X:
                lab.park(X)
            if t[1] == P and before is None:
                before = lab.copy()
                before.park(P)
            if t[1] == endpoint:
                assert bank.stock[ids[endpoint]] == 2
                if on_arrival is not None:
                    on_arrival(lab)
                lab.park(endpoint)
        if bank.settled:
            break
    assert bank.settled
    record = dict(source=origin, setup=setup, tickets=tickets)
    if mode == "vacant":
        assert not tickets
        return record, None, None
    assert [t[:2] for t in tickets] == [list(x) for x in zip(path,path[1:])]
    departed = [P, *route[:-1]]
    start = before.price_state(departed)
    rewind = []
    for u in departed:
        for _ in range(2):
            lab.funds(u,1)
            lab.command([ids[u]])
            t = lab.ticket(u)
            lab.park(t[1])
            rewind.append(t)
    record.update(start=start, end=lab.price_state(departed), rewind=rewind)
    assert record["start"] == record["end"]
    return record,before,lab


def sample(parent, buyers, first_held, configs):
    lab = A["Lab"](A["clone"](parent.b,parent.ids,space=260000 if len(configs)>100 else 4000),parent.ids)
    stock = lab.b.stock
    commissioning = lab.standard("split")
    initial = lab.price_state(SITES)
    shots = []
    for trial, phase in enumerate(configs):
        align = bytearray()
        for u,k in zip(SITES, phase, strict=True):
            while lab.b.hand[lab.ids[u]] != k:
                lab.funds(u,1)
                lab.command([lab.ids[u]])
                t = lab.ticket(u)
                align.extend(t[2:4])
                lab.park(t[1])
        pulses = []
        for i, start in enumerate(buyers):
            trace = bytearray()
            if start not in OUT:
                if trial or i in first_held:
                    assert stock[lab.b.a.sink] > 0
                    stock[lab.b.a.sink] -= 1
                lab.funds(start,1)
                u = start
                while u in SITES:
                    lab.command([lab.ids[u]])
                    t = lab.ticket(u)
                    trace.extend(t[2:4])
                    u = t[1]
                assert u in OUT
                lab.park(u)
            pulses.append(trace.hex())
        shots.append([align.hex(),pulses])
    return dict(initial=initial,commissioning=commissioning,buyers=buyers,first_held=first_held,shots=shots)


def run(width,sense,route,all_phases):
    records = {}
    for mode in ("vacant","replacement","original"):
        traces, before, after = free_flight(width,sense,route,mode)
        records[mode] = traces
    assert records["original"] == records["replacement"]
    rewind = traces["rewind"]
    funding = [t[0] for t in rewind]
    credits = [t[1] for t in rewind]
    enrolled = list(range(len(PHASES))) if all_phases else list(range(0,len(PHASES),137))
    configs = [PHASES[j] for j in enrolled]
    choices = {
        "enter": (before,[P,T],[0]),
        "exit": (after,[route[-1],T],[0]),
        "funded": (before,[P,T,*funding],[0]),
        "recovered": (after,[route[-1],T,*credits],[0,*range(2,2+len(credits))]),
        "same_gain": (after,[route[-1],Z,*credits],[0,*range(2,2+len(credits))]),
    }
    return dict(cases=records,indices=enrolled,exposures={
        k:sample(lab,v,ho,configs) for k,(lab,v,ho) in choices.items()})


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for width,sense in ((3,1),(4,-1)):
        for key,route in (("old",[Y]),("held",[N,Z])):
            data[f"{width}/{sense}/{key}"] = run(width,sense,route,width==3)
            print("Completed",width,sense,key,flush=True)
    data = json.dumps(data,separators=(",",":"),sort_keys=True).encode()
    f = HERE / "receipts.json.gz"
    if sys.argv[1:] and not f.exists():
        f.write_bytes(gzip.compress(data,mtime=0))
    assert gzip.decompress(f.read_bytes()) == data
