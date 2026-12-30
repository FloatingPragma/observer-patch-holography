"""Apply two physical receipt clocks to the actual eighth and ninth flight cuts."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parent / "acquire.py"))
G = FLIGHT["G"]
P, Y, X = (G[n] for n in ("P", "Y", "X"))
T, B, R, N = (G["MAP"][u] for u in (32676884, 32676891, 32676866, 32676893))
O, K = 32676864, 32676871
LINE = (T, B, P, Y, R)
PERIOD = {"line": 144, "branch": 368}


def flight(width, sense):
    original, ids, _ = FLIGHT["TRAP"]["mounted"](width, sense, "flight", X)
    lab = FLIGHT["Lab"](FLIGHT["clone"](original, ids), ids)
    guide = G["GUIDE"]
    for u, v in zip(guide, (*guide[1:], G["END"])):
        lab.face(u, v, [])
    lab.funds(X, 1)
    b = lab.b
    b.progress[1] = 0
    tickets, cuts = [], {}
    for _ in range(45):
        if b.settled:
            break
        before = b.debit.copy()
        rc = lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
        )
        assert rc == 0
        for i in np.flatnonzero(b.debit != before):
            t = lab.ticket(lab.names[int(i)])
            tickets.append(t)
            if t[0] == X:
                lab.park(X)
            if t[1] in (P, Y):
                assert b.stock[ids[t[1]]] == 2 and b.stock[ids[X]] == 0
                cuts[t[1]] = lab.copy()
            if t[0] == Y:
                lab.park(t[1])
    assert b.settled and len(tickets) == 10
    return tickets, cuts


def survey(cut, buyer, mode, history, gate=None, *, extra=()):
    # A closed office may receive, but only the enrolled workers issue.
    crew = LINE if mode == "line" else (*LINE, N)
    pilots = (K, *extra)
    roster = {v for u in (*crew, O, *pilots) for v in (u, *G["PEERS"](u))}
    lab = FLIGHT["Lab"](FLIGHT["clone"](cut.b, cut.ids, roster=roster), cut.ids)
    b, ids = lab.b, lab.ids
    assert all(set(G["PEERS"](pilot)).isdisjoint(crew) for pilot in pilots)
    assert set(G["PEERS"](O)) & set(crew) == {R}
    lab.park(buyer)
    for u in (*crew, *pilots):
        if b.stock[ids[u]] == 0:
            lab.funds(u, 1)
        assert b.stock[ids[u]] == 1
    old = b.credit + b.debit
    initial = lab.price_state((*crew, *pilots, O))
    graph = {
        u: [list(G["PEERS"](u)), [lab.names.get(int(i)) for i in b.priority[ids[u]]]]
        for u in roster
    }
    if history in ("release", "twelve"):
        b.stock[b.a.sink] -= 1
        lab.funds(buyer, 1)
        if history == "twelve":
            lab.funds(buyer, 11)
    elif history == "replacement":
        lab.funds(buyer, 1)
    elif history == "standardT":
        lab.funds(T, 1)
    elif history == "standardR":
        lab.funds(R, 1)
    elif isinstance(history, tuple):
        for station, count in history:
            lab.funds(station, count)
    else:
        assert history == "parked"

    def clear():
        while True:
            issued = False
            for u in crew:
                i = ids[u]
                count = int(b.stock[i]) - 1
                if count > 0:
                    issued = True
                    lab.command([i] * count)
            if not issued:
                return

    def close():
        for pilot in pilots:
            lab.funds(pilot, 3)
            lab.command([ids[pilot]] * 3)

    clear()
    close()
    start = b.credit + b.debit
    # Match O's first post-calibration inquiry and keep the enclosing pilot.
    length = 21 + 2 * PERIOD[mode] if gate is None else gate
    bid = None
    for shot in range(1, length + 1):
        if shot == gate:
            # Count the previous receipts and remove their stock. Exactly one
            # resident stays, so a new science receipt alone can fund the job.
            held = int(b.stock[ids[O]]) - 1
            assert held >= 0
            for _ in range(held):
                lab.park(O)
        lab.funds(T, 1)
        clear()
        if shot == gate:
            i = ids[O]
            script = np.asarray([i], dtype=np.int32)
            args = (
                ctypes.byref(lab.view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                script.ctypes.data,
                1,
            )
            code = lab.engine.mounted(*args)
            assert code in (0, 8)
            if code == 8:
                lab.funds(O, 1)
                lab.command([i])
            bid = dict(shot=shot, held=held, cost=int(code == 8), ticket=lab.ticket(O))
        close()
    books = lab.pages(start)
    setup = {
        str(u): b.words(ids[u])[old[ids[u]] : start[ids[u]]].tobytes().hex()
        for u in graph
    }
    return dict(
        initial=initial,
        graph=graph,
        setup=setup,
        books=books,
        bid=bid,
        observerStart=int(start[ids[O]]),
    )


def cycle(row):
    inc = row["graph"][O][1]
    ops = bytes.fromhex(row["books"][str(O)])
    hit, close = (bytes([3 + inc.index(u)]) for u in (R, K))
    pieces = ops.split(close)
    assert not pieces[-1] and all(p == hit * len(p) for p in pieces)
    return tuple(len(p) for p in pieces[:-1])


def campaign(width, sense):
    tickets, cuts = flight(width, sense)
    rows = {}
    for mode, period in PERIOD.items():
        for u in (P, Y):
            cases = ("parked", "release", "replacement", "standardT", "standardR")
            if mode == "line":
                cases += ("twelve",)
            samples = {case: survey(cuts[u], u, mode, case) for case in cases}
            if mode == "line":
                base = cycle(samples["parked"])[21 : 21 + period]
                assert sum(base) == 1
                step = 8 if u == P else 21
                # Predict the bill from a different, parked reference. These
                # two gates are fixed before the priced branches are opened.
                bright = 22 + (base.index(1) - 12 * step) % period
                dark = 22 + (bright - 22 + 1) % period
                for shot in (bright, dark):
                    samples[f"gate{shot}"] = survey(cuts[u], u, mode, "twelve", shot)
            rows[f"{mode}/{u}"] = samples
    return {"tickets": tickets, "rows": rows}


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    samples = {}
    for width, sense in ((3, 1), (4, -1), (3, -1), (4, 1)):
        print(width, sense, flush=True)
        samples[f"{width}/{sense}"] = campaign(width, sense)
    raw = json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
