"""One matched physical incident on marked, independently identified optical catches."""
from pathlib import Path
from runpy import run_path
from collections import deque
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OPTICAL = HERE.parents[1]
ORIGINAL = run_path(str(OPTICAL / "two_analysers/originals/acquire.py"))
ASSAY = ORIGINAL["ASSAY"]
NATIVE = ASSAY["NATIVE"]
X, L = ORIGINAL["X"], ORIGINAL["L"]
R, U, V = 32676866, 32670739, 32676879
FRESH = 32676872
SITES = [R, X, L, U, V, FRESH, 32676874]
ENDS = [L, X, U, V]


def readings(b, ids, names):
    return ORIGINAL["survey"](b, ids, names, SITES)


def survey(b, ids, names, radius):
    active = {L}
    for _ in range(radius):
        active |= {names[int(j)] for u in active for j in b.near[ids[u]]}
    if radius == 2:
        # This worker lacks one physical exterior payee on collar three.
        active.remove(32670742)
    rim = active | {names[int(j)] for u in active for j in b.near[ids[u]]}
    inside = sorted(ids[u] for u in active)

    def purchase(buyer, commissioning=False):
        shot = NATIVE["fork"](b)
        if commissioning:
            shot.stock[inside] += 4
        elif buyer is not None:
            shot.stock[ids[buyer]] += 384
        stock = shot.stock.copy()
        hand = shot.hand.copy()
        todo = deque(i for i in inside if stock[i] > 1)
        script = []
        count = np.zeros_like(stock)
        while todo:
            i = todo.popleft()
            steps = 3 if commissioning else int(stock[i] - 1)
            for _ in range(steps):
                j = int(b.near[i, hand[i]])
                assert stock[i] >= 2 and j < b.a.sink
                stock[i] -= 1
                stock[j] += 1
                hand[i] = (hand[i] + 1) % 3
                script.append(i)
                count[i] += 1
                count[j] += 1
                if j in inside and stock[j] == 2 and not commissioning:
                    todo.append(j)
        before = shot.credit + shot.debit
        shot.start = np.r_[np.int64(0), np.cumsum(before + count)]
        shot.tape = np.zeros(int(shot.start[-1]), dtype=np.uint8)
        for i in np.flatnonzero(before):
            shot.tape[shot.start[i]:shot.start[i]+before[i]] = b.words(i)
        if script:
            ops = np.asarray(script, dtype=np.int32)
            view = NATIVE["View"](*(getattr(shot, k).ctypes.data for k in NATIVE["FIELDS"]))
            assert NATIVE["native"]().mounted(ctypes.byref(view), shot.a.sink, shot.a.bea,
                shot.front.shape[1], ops.ctypes.data, len(ops)) == 0
        assert np.array_equal(shot.stock, stock) and np.array_equal(shot.hand, hand)
        assert np.array_equal(shot.credit + shot.debit, before + count)
        return {u: shot.words(ids[u])[before[ids[u]]:].tobytes().hex() for u in rim}

    return dict(ends=ENDS, dose=384,
                near={u: [names[int(j)] for j in b.near[ids[u]]] for u in active},
                priority={u: [names[int(j)] for j in b.priority[ids[u]] if j >= 0] for u in rim},
                stock={u: int(b.stock[ids[u]]) for u in rim},
                hand={u: int(b.hand[ids[u]]) for u in active},
                commissioning=purchase(None, commissioning=True),
                rows={str(u): purchase(u)
                      for u in (None, *ENDS)})


def trial(parent, ids, names, nturn, mode, range_book=None):
    b = NATIVE["fork"](parent)
    view = NATIVE["View"](*(getattr(b, k).ctypes.data for k in NATIVE["FIELDS"]))
    engine = NATIVE["native"]()
    readings_before = readings(b, ids, names)
    total = int(b.stock.sum())

    def retire(u):
        assert b.stock[ids[u]] > 0
        b.stock[ids[u]] -= 1
        b.stock[b.a.sink] += 1

    def grant(u):
        b.stock[ids[u]] += 1
        b.progress[1] = 0

    def take():
        old = b.credit + b.debit
        payers = np.flatnonzero(b.stock[:-1] > 1)
        if not len(payers):
            return None
        assert len(payers) == 1
        i = int(payers[0])
        j = int(b.near[i, b.hand[i]])
        for _ in range(3):
            code = engine.advance(ctypes.byref(view), b.a.sink, b.a.bea,
                                  b.front.shape[1], 0, 1)
            assert code == 0
            if int(b.credit[j] + b.debit[j]) > old[j]:
                break
        delta = ASSAY["delta"](b, old, names)
        assert set(delta) == {str(names[i]), str(names[j])}
        assert len(delta[str(names[i])]) == len(delta[str(names[j])]) == 2
        return [names[i], names[j], int(b.debit[i]), int(b.credit[j]), delta]

    turns = []
    for k in range(2):
        grant(L)
        if k < nturn:
            ticket = take()
            retire(ticket[1])
            turns.append(ticket)
        else:
            retire(L)
            turns.append(None)
    assert b.stock[ids[L]] == 1 and b.stock[b.a.sink] == parent.stock[parent.a.sink] + 2
    if mode in ("parked", "replacement"):
        retire(X)
    if mode == "replacement":
        grant(X)
    ready = readings(b, ids, names)
    cuts = []
    if mode != "off":
        grant(R)
    for k in range(3):
        ticket = take()
        if ticket is None:
            break
        where = [names[int(i)] for i in np.flatnonzero(b.stock[:-1] > 1)]
        cuts.append(dict(ticket=ticket, active=where, registers=readings(b, ids, names)))
        if k == 1 and range_book is not None:
            for rad in (1, 2):
                range_book[str(rad)] = survey(b, ids, names, rad)
    assert int(b.stock.sum()) == total + 2 + int(mode == "replacement") + int(mode != "off")
    result = dict(start=readings_before, turns=turns, ready=ready, cuts=cuts,
                  collected=int(b.stock[b.a.sink] - parent.stock[parent.a.sink]))
    if nturn == 1 and mode in ("caught", "replacement"):
        assert not np.any(b.stock[:-1] > 1) and b.stock[ids[V]] == 1
        for site in (X, L, V):
            assert b.stock[ids[site]] == 1
            retire(site)
        cleared = readings(b, ids, names)
        replies = []
        for payer, number in ((L, 2), (V, 3)):
            grant(payer)  # Empty interrogated station gets its resident back.
            assert take() is None
            for _ in range(number):
                grant(payer)
                ticket = take()
                recipient = ticket[1]
                received = readings(b, ids, names)[str(recipient)]
                retire(recipient)
                replies.append(dict(ticket=ticket, receiver=received))
        result["queries"] = dict(cleared=cleared, replies=replies,
                                 final=readings(b, ids, names),
                                 collected=int(b.stock[b.a.sink] - parent.stock[parent.a.sink]))
    return result


def collect(width, sense, source):
    b, ids, names = ASSAY["caught"](width, sense, source, 3, 12)
    reference = ORIGINAL["ASSAY"]["reference_books"]()[f"{sense}/{source}"]["rows"]["3/12"]
    assert ASSAY["meter"](NATIVE["fork"](b), ids, names, (1, 1)) == reference["work"]
    rows = {}
    ranges = {}
    for nturn in range(3):
        for mode in ("caught", "parked", "replacement", "off"):
            key = f"{nturn}/{mode}"
            run_ruler = sense == 1 and source == 1 and mode == "caught"
            if run_ruler:
                ranges[str(nturn)] = {}
            rows[key] = trial(b, ids, names, nturn, mode,
                              ranges[str(nturn)] if run_ruler else None)
    return dict(rows=rows, ranges=ranges,
                chart={u: [[names.get(int(j)) for j in a[ids[u]]]
                           for a in (b.near, b.priority)] for u in SITES})


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    book = {}
    for width in (3, 4):
        for sense in (-1, 1):
            for source in (1, 13):
                book[f"{width}/{sense}/{source}"] = collect(width, sense, source)
                print("Checked", width, sense, source, flush=True)
    raw = json.dumps(book, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    main()
