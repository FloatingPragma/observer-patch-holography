"""Acquire independent work offers and exterior probe shots on the native law."""
import ctypes
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
DESIGN = run_path(str(HERE / "design.py"))
PRICE = LAB["PRICE"]
K = PRICE["K"]
PAY = LAB["SP"]["ACQ"]["PAY"]


def opening(bank, nodes, early, source, dose, receiver=None, supplemental=0):
    # The independent queue sizes the archive with future grants included.
    # Only for a direct purchase test do they enter at release.
    stock = bank.a.stock.copy()
    stock[nodes[source]] += dose
    if supplemental:
        stock[nodes[receiver]] += supplemental
    b = type(bank)(replace(bank.a, stock=stock))
    b.stock[:] = bank.a.stock
    for job in early:
        receipt = PAY(b, nodes[job[0]])
        assert list(map(int, receipt)) == job
    return b


def fund(bank, u, dose):
    view = K["View"](*(getattr(bank, k).ctypes.data for k in K["FIELDS"]))
    ops = (ctypes.c_int32 * 2)(-u-1, dose)
    assert K["native"]().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                 bank.front.shape[1], ctypes.addressof(ops), 2) == 0


def weigh(parent, nodes, early, ring, reverse, dose):
    bank = opening(parent, nodes, early, ring[0], dose)
    if dose:
        fund(bank, nodes[ring[0]], dose)
    offers = {str(u): [PRICE["purchase"](bank, nodes[u], extra) for extra in (False, True)]
              for u in dict.fromkeys(ring)}
    start = bank.credit + bank.debit
    bank.advance(reverse=reverse)
    assert bank.settled
    books = {str(u): bank.words(i)[start[i]:].tobytes().hex() for u, i in nodes.items()}
    return [offers, books]


def probe(parent, nodes, early, ring, reader, chart, reverse, k, route, dose, pulses=None):
    a, _, p, s = reader
    if route:
        p, = set(chart[ring[6]][0])-set(ring)
        s, = set(chart[ring[5]][0])-set(ring)
        a = ring[6]
    doors = chart[p][0]
    trigger = (doors.index(a)+1) % 3
    pulses = dict(pulses or {})
    bank = opening(parent, nodes, early, p, dose, s, len(pulses))
    start = bank.credit + bank.debit
    source = nodes[p]
    view = K["View"](*(getattr(bank, name).ctypes.data for name in K["FIELDS"]))
    missing = k+route
    hits, receiver, adjustments = 0, nodes[s], []
    tickets = []
    while missing or pulses:
        assert not bank.settled
        j = len(bank.words(source))
        before = len(bank.words(receiver))
        assert K["native"]().advance(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                     bank.front.shape[1], reverse, 1) == 0
        if missing:
            missing -= sum(int(w) % 8 == trigger for w in bank.words(source)[j:])
            if not missing:
                cut = bank.credit + bank.debit
                fund(bank, source, dose)
                tickets = [list(map(int, PAY(bank, source))) for _ in range(dose)]
        if pulses:
            votes = [int(w) % 8 for w in bank.words(receiver)[before:]]
            hits += votes.count(1)
            if hits in pulses:
                assert votes[-1] == 1
                now = pulses.pop(hits)
                fund(bank, receiver, 1)
                label = int(len(bank.words(receiver))-start[receiver])
                job = list(map(int, PAY(bank, receiver))) if now else []
                adjustments.append([hits, label, job])
    bank.advance(reverse=reverse)
    assert bank.settled
    sites = {p, s, *doors, *chart[s][0], *(q for _, q, *_ in tickets)}
    pages = {}
    for u in sites:
        j = nodes[u]
        pages[str(u)] = [int(cut[j]-start[j]), bank.words(j)[start[j]:].tobytes().hex()]
    return [tickets, pages, adjustments] if adjustments else [tickets, pages]


def main():
    data = {}
    table = list(DESIGN["designs"](6))[2]
    for level in (202, 5):
        _, readers, rings, chart, sites = DESIGN["layout"](level)
        for reverse in (False, True):
            for i, (reader, ring) in enumerate(zip(readers, rings, strict=True)):
                for arm in "-fob":
                    setting = "-"*i + arm + "-"*(2-i)
                    parent, nodes, early = LAB["prepare"](
                        level, reverse, chart, sites, rings, setting, table)
                    prices = [weigh(parent, nodes, early, ring, reverse, d) for d in (0, 1)]
                    shots = {}
                    for k in range(3, 9 if level == 202 else 5):
                        for r in (0, 1):
                            shots[f"{k}/{r}"] = [
                                probe(parent, nodes, early, ring, reader, chart, reverse, k, r, d)
                                for d in (1, 2)]
                    data[f"{level}/{int(reverse)}/{i}/{arm}"] = [prices, shots]
                print(level, reverse, i, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "rim.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
