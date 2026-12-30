"""Price nine ordinary jobs on each inquiry after stopping the optical flight."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
METER = PI / "energy/rest_pair/optical_x/mobile_meter/single_redemption"
LAB = run_path(str(METER / "acquire.py"))
S, OLD, G = LAB["S"], LAB["OLD"], LAB["G"]
CREW, OUT = LAB["CREW"], tuple(G["OUT"])
C, N, T, M, Z, P, W, Y = CREW


def survey(cut, at, gift):
    # Once during loading, "catch" redeems the held optical unit; an integer
    # input instead supplies a new standard deposit at that physical address.
    roster = sorted({v for u in (*CREW, *OUT) for v in (u, *G["PEERS"](u))})
    ids = cut.ids
    lab = OLD["Lab"](OLD["clone"](cut.b, ids, space=32000, roster=roster), ids)
    bank = lab.b
    assert bank.stock[ids[at]] == 2 and bank.stock[ids[LAB["A"]["X"]]] == 0
    lab.park(at)
    for u in (*CREW, *OUT):
        if bank.stock[ids[u]] == 0:
            lab.funds(u, 1)
        while bank.stock[ids[u]] > 1:
            lab.park(u)
    # Two boundary links empty into the absorbing collector. Align the priced
    # job at every cashier with a named payee, then restore its ready door on
    # every inquiry with two separately funded jobs. A restoration paid to
    # the collector is already in custody and has only the issuer's ticket.
    for v in OUT:
        i = ids[v]
        if bank.near[i, bank.hand[i]] == bank.a.sink:
            lab.funds(v, 1)
            lab.command([i])
        assert bank.near[i, bank.hand[i]] != bank.a.sink
    start = bank.credit + bank.debit
    initial = lab.price_state((*CREW, *OUT))
    graph = {
        u: [
            [lab.names.get(int(i)) for i in ports[ids[u]]]
            for ports in (bank.near, bank.priority)
        ]
        for u in roster
    }
    payers = [(v, ids[v], np.asarray([ids[v]], dtype=np.int32)) for v in OUT]
    reset = {}
    for v, i, _ in payers:
        d = int(bank.hand[i])
        destinations = [graph[v][0][(d + k) % 3] for k in range(3)]
        reset[v] = destinations
    free = bytearray()
    for step, driver in enumerate((None, *S["schedule"]())):
        if step == 0 and gift == "catch":
            bank.stock[bank.a.sink] -= 1
            lab.funds(at, 1)
        elif step == 0 and gift is not None:
            lab.funds(gift, 1)
        elif driver is not None:
            lab.funds(driver, 1)
        while True:
            paid = False
            for u in CREW:
                i = ids[u]
                count = int(bank.stock[i]) - 1
                if count > 0:
                    lab.command([i] * count)
                    paid = True
            if not paid:
                break
        # Each buyer first tries its ordinary next job with zero new grants.
        # The payee immediately parks the payment, including a return to a
        # working neighbour. This prevents cash-out traffic from driving it.
        relieved = 9
        for j, (v, i, command) in enumerate(payers):
            code = lab.engine.mounted(
                ctypes.byref(lab.view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                command.ctypes.data,
                1,
            )
            if code == 8:
                lab.funds(v, 1)
                lab.command([i])
            else:
                assert code == 0 and relieved == 9
                relieved = j
            priced, *other = reset[v]
            lab.park(priced)
            lab.command([-i - 1, 2, i, i])
            for dest in other:
                if dest is not None:
                    lab.park(dest)
        free.append(relieved)
    return dict(
        graph=graph,
        initial=initial,
        books=lab.pages(start),
        free=free.hex(),
        last=lab.price_state((*CREW, *OUT)),
    )


def run(width, sense):
    tickets, cuts = LAB["A"]["flight"](width, sense)
    cases = {
        "P/blank": (P, None),
        "P/catch": (P, "catch"),
        "Y/blank": (Y, None),
        "Y/catch": (Y, "catch"),
    }
    for name, u in (
        ("T", T),
        ("Z", Z),
        ("C", C),
        ("N", N),
        ("shared", 33363974),
        ("west", 32670726),
        ("east", 32676864),
    ):
        cases["P/" + name] = (P, u)
    result = {"flight": tickets, "trials": {}}
    for name, (at, gift) in cases.items():
        row = survey(cuts[at], at, gift)
        chart = row.pop("graph")
        if "graph" not in result:
            result["graph"] = chart
        assert result["graph"] == chart
        result["trials"][name] = row
    print(width, sense, len(cases), "histories", flush=True)
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {f"{w}/{s}": run(w, s) for w, s in ((5, 1), (6, -1))}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
