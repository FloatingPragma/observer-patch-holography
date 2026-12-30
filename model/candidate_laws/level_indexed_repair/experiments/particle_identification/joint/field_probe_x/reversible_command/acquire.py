"""Operate the same reversible N door on the registered optical capture cuts."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FORK = run_path(
    str(
        HERE.parents[2]
        / "energy/rest_pair/optical_x/mobile_meter/fork_balance/acquire.py"
    )
)
LAB = FORK["OPTICAL"]
N, W, P, Z = (FORK[u] for u in ("N", "W", "P", "Z"))
CREW = (N, W, P, Z)
PEERS = FORK["CHART"]["PEERS"]
OUT = sorted({v for u in CREW for v in PEERS(u)} - set(CREW))
assert len(OUT) == 6
ROSTER = {v for u in (*CREW, *OUT) for v in (*PEERS(u), u)}
WORDS = {
    "idle": (),
    "plus": (1,),
    "minus": (2,),
    "plus_minus": (1, 2),
    "minus_plus": (2, 1),
}


def copy(cut):
    return LAB["Lab"](LAB["clone"](cut.b, cut.ids, space=60, roster=ROSTER), cut.ids)


def snapshot(lab):
    return lab.price_state((*CREW, *OUT))


def commissioned(cut, u):
    lab = copy(cut)
    initial = snapshot(lab)
    assert initial[str(u)][0] == 2
    lab.park(u)
    prep = []
    # Restore one resident per working and measuring site while the science
    # deposit is out of circuit. Every collected preparation payout is parked.
    for v in (*CREW, *OUT):
        i = lab.ids[v]
        while lab.b.stock[i] > 1:
            lab.park(v)
            prep.append(["withdraw", v])
        if lab.b.stock[i] == 0:
            lab.funds(v, 1)
            prep.append(["fund", v])
    for v in CREW:
        lab.face(v, W if v == N else N, prep)
    for v in OUT:
        # Fixed physical target: the neighbouring star leaf. Recorded on
        # separate buyer copies so its return cannot drive the science.
        (leaf,) = set(PEERS(v)).intersection(CREW)
        lab.face(v, leaf, prep)
    assert all(s == 1 for s, h in snapshot(lab).values())
    return lab, dict(stock_before=initial, start=snapshot(lab), prep=prep)


def single(base, at, mode, word, current):
    lab = copy(base)
    if mode == "catch":
        lab.b.stock[lab.b.a.sink] -= 1
        lab.funds(at, 1)
    elif mode == "fresh":
        lab.funds(at, 1)
    else:
        assert mode == "parked"
    before = snapshot(lab)
    command = []
    for block in (3,) if word == "turn_p" else WORDS[word]:
        part = []
        for payer in (
            (P,) * 3
            if word == "turn_p"
            else ((P,) * 3 if current and block == 1 else ()) + (N,) * block
        ):
            lab.funds(payer, 1)
            lab.command([lab.ids[payer]])
            t = lab.ticket(payer)
            lab.park(t[1])
            part.append(t)
        command.append(part)
    after = snapshot(lab)
    science = []
    # On this mount at most one unit can be spent in the four-site star.
    # Thus native service of its only affordable payer has a unique order.
    while True:
        ready = [v for v in CREW if lab.b.stock[lab.ids[v]] > 1]
        if not ready:
            break
        (v,) = ready
        lab.command([lab.ids[v]])
        science.append(lab.ticket(v))
    views = snapshot(lab)
    offers = {}
    for v in OUT:
        # Six independent outgoing offers, with all other workers held;
        # restore the buyer and payee after each by using a fresh cut copy.
        c = copy(lab)
        i = c.ids[v]
        marks = c.b.credit + c.b.debit
        idx = np.asarray([i], dtype=np.int32)
        status = c.engine.mounted(
            ctypes.byref(c.view),
            c.b.a.sink,
            c.b.a.bea,
            c.b.front.shape[1],
            idx.ctypes.data,
            1,
        )
        assert status in (0, 8)
        denied = c.pages(marks) if status else None
        if status:
            assert not denied
            c.funds(v, 1)
            c.command([i])
        offers[v] = [status, denied, c.ticket(v), c.pages(marks)]
    return dict(
        before=before,
        command=command,
        after=after,
        science=science,
        stopped=views,
        offers=offers,
    )


def campaign(width, sense, current, isolated=False):
    flight, cuts = FORK["catch"](width, sense, P, True, stop_numbers=(6, 7, 8))
    alternate, (to_z,) = FORK["catch"](width, sense, Z, True, stop_numbers=(8,))
    data = {}
    for label, at, cut in zip(
        ("W", "N", "P", "Z"), (W, N, P, Z), (*cuts, to_z), strict=True
    ):
        lab, prep = commissioned(cut, at)
        chart = {
            v: [
                [lab.names.get(int(j)) for j in arr[lab.ids[v]]]
                for arr in (lab.b.near, lab.b.priority)
            ]
            for v in (*CREW, *OUT)
        }
        raw = {
            f"{mode}/{word}": single(lab, at, mode, word, current)
            for mode in ("parked", "catch", "fresh")
            for word in (("turn_p",) if isolated else WORDS)
        }
        data[label] = dict(preparation=prep, chart=chart, rows=raw)
        print(width, sense, label, flush=True)
    return dict(flight=flight, alternate=alternate, stops=data)


if __name__ == "__main__":
    assert __debug__ and set(sys.argv[1:]) <= {"--record", "--current", "--isolated"}
    current = "--current" in sys.argv
    isolated = "--isolated" in sys.argv
    assert not (isolated and current)
    data = {f"{w}/{s}": campaign(w, s, current, isolated) for w, s in ((5, 1), (6, -1))}
    path = HERE / (
        "equal_cost.json.gz"
        if isolated
        else "current.json.gz"
        if current
        else "books.json.gz"
    )
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
