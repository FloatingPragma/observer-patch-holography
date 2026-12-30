"""A first bid at Z precedes the science clock on the original P flight cut."""

import ctypes
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parents[1] / "acquire.py"))
CLOCK, FORK = F["CLOCK"], F["FORK"]
Z, W, N, P = (F[k] for k in ("Z", "W", "N", "P"))
RECEIVER, K, T, Y = (CLOCK[k] for k in ("O", "K", "T", "Y"))
C = 33358338
CREW = (*CLOCK["LINE"], N)
SITES = dict(T=T, Z=Z, C=C, N=N, W=W, P=P, Y=Y)


def price(lab, u):
    i = lab.ids[u]
    b = lab.b
    command = np.asarray([i], dtype=np.int32)
    status = lab.engine.mounted(
        ctypes.byref(lab.view),
        b.a.sink,
        b.a.bea,
        b.front.shape[1],
        command.ctypes.data,
        1,
    )
    assert status in (0, 8)
    if status:
        lab.funds(u, 1)
        lab.command([i])
    return {"grants": int(status == 8), "ticket": lab.ticket(u)}


def trial(cut, name, gate, triggered):
    peers = CLOCK["G"]["PEERS"]
    roster = {v for u in (*CREW, K, RECEIVER, Z, C) for v in (u, *peers(u))}
    lab = CLOCK["FLIGHT"]["Lab"](
        CLOCK["FLIGHT"]["clone"](cut.b, cut.ids, roster=roster), cut.ids
    )
    b, ids = lab.b, lab.ids
    assert b.stock[ids[P]] == 2 and b.stock[ids[CLOCK["X"]]] == 0
    lab.park(P)
    for u in (*CREW, K, Z):
        if b.stock[ids[u]] == 0:
            lab.funds(u, 1)
        assert b.stock[ids[u]] == 1
    initial = lab.price_state((*CREW, K, RECEIVER, Z))
    starts = {u: [int(b.debit[ids[u]]), int(b.credit[ids[u]])] for u in roster}
    graph = {
        u: [
            [lab.names.get(int(i)) for i in ports[ids[u]]]
            for ports in (b.near, b.priority)
        ]
        for u in roster
    }
    if name == "catch":
        b.stock[b.a.sink] -= 1
        lab.funds(P, 1)
    elif name != "blank":
        for ch in name:
            lab.funds(SITES[ch], 1)
    old = b.debit + b.credit
    z = price(lab, Z)
    lab.park(z["ticket"][1])
    early = lab.pages(old)
    old = b.debit + b.credit
    for step in range(gate + 1):
        if step:
            if step == gate and not triggered:
                removed = int(b.stock[ids[RECEIVER]]) - 1
                assert removed >= 0
                for _ in range(removed):
                    lab.park(RECEIVER)
            lab.funds(T, 1)
        while True:
            paid = False
            for u in CREW:
                n = int(b.stock[ids[u]]) - 1
                if n > 0:
                    lab.command([ids[u]] * n)
                    paid = True
            if not paid:
                break
        if not triggered or step < gate - 1:
            if step == gate:
                late = price(lab, RECEIVER)
            lab.command([-ids[K] - 1, 3, ids[K], ids[K], ids[K]])
            continue
        lab.funds(K, 3)
        for _ in range(3):
            lab.command([ids[K]])
            ticket = lab.ticket(K)
            if ticket[1] != RECEIVER:
                continue
            if step == gate - 1:
                before_ticket = ticket
                removed = int(b.stock[ids[RECEIVER]]) - 1
                assert removed >= 0
                for _ in range(removed):
                    lab.park(RECEIVER)
            else:
                closing = ticket
                # The observer has received its own closing pilot payment.
                # Retire just that unit before offering the priced science job.
                lab.park(RECEIVER)
                late = price(lab, RECEIVER)
    row = dict(
        initial=initial,
        start=starts,
        early=early,
        books=lab.pages(old),
        z=z,
        o=late,
        removed=removed,
    )
    if triggered:
        row.update(opening_tick=before_ticket, closing_tick=closing)
    return graph, row


def run(width, sense, triggered):
    launch, (cut,) = FORK["catch"](width, sense, P, True, stop_numbers=(8,))
    cases = [
        "blank",
        "catch",
        *SITES,
        *("".join(x) for x in combinations_with_replacement("TZCN", 2)),
    ]
    data = {"flight": launch["tickets"], "trials": {}}
    for gate in (134, 135):
        for name in cases:
            chart, row = trial(cut, name, gate, triggered)
            if "graph" not in data:
                data["graph"] = chart
            assert data["graph"] == chart
            data["trials"][f"{gate}/{name}"] = row
    print(width, sense, len(data["trials"]), "physical trials", flush=True)
    return data


if __name__ == "__main__":
    flags = sys.argv[1:]
    assert (
        __debug__
        and len(flags) == len(set(flags))
        and set(flags) <= {"--record", "--before"}
    )
    triggered = "--before" not in flags
    archive = {f"{w}/{s}": run(w, s, triggered) for w, s in ((5, 1), (6, -1))}
    raw = json.dumps(archive, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / ("books.json.gz" if triggered else "before.json.gz")
    if "--record" in flags and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
