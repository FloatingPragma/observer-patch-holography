"""Make one funded contact, collect or retain it, and release ordinary service."""
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
OPENING = run_path(str(HERE.parent / "wider.py"))["opening"]
from engine import FIELDS, Settlement, View, native, totals


def trial(radius, reverse, operation):
    opening, sites = OPENING(radius, reverse)
    source, catcher = sites[-1, -1], sites[0, 0]
    stock = opening.stock.copy()
    stock[source] += 1
    b = Settlement(replace(opening, stock=stock))
    def name(index):
        return 2 * int(opening.names[index // 2]) + index % 2

    assert (name(source), name(catcher)) == (65171, 65180)
    assert b.stock[source] == 2

    ticket = None
    if operation != "sham":
        ticket = LAB["BASE"]["PAY"](b, source)
        assert ticket[:2] == ["65171", "65180"] and ticket[-2:] == [1, 1]
    withdrawal = None
    if operation != "keep":
        at = source if operation == "sham" else catcher
        before = int(b.stock[at])
        b.stock[at] -= 1
        withdrawal = [name(at), before, int(b.stock[at])]
    if operation == "collect":
        assert np.array_equal(b.stock, opening.stock)
    assert b.stock.sum() + int(withdrawal is not None) == stock.sum()
    paid_prefix = b.sent.copy()
    expected = totals(replace(opening, stock=b.stock.copy(), hand=b.hand.copy()))
    v = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    err = native().advance(ctypes.byref(v), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1)
    assert err == 0 and b.settled
    assert all(np.array_equal(x, y) for x, y in
               zip((b.stock, b.hand, b.sent - paid_prefix), expected, strict=True))
    detectors = [sites[1 + 3 * i, -3] for i in range(5)]
    roster = {source, catcher, *detectors}
    for det in detectors:
        roster.update(map(int, b.near[det]))
    books = {name(i): b.words(i).tobytes().hex() for i in sorted(roster)}
    doors = {name(i): [[name(int(j)) for j in table[i]]
                       for table in (b.near, b.priority)] for i in sorted(roster)}
    return dict(ticket=ticket, withdrawal=withdrawal, detectors=list(map(name, detectors)),
                books=books, doors=doors)


def main():
    data = {}
    for radius in (44, 68):
        for reverse in (False, True):
            for arm in ("collect", "keep", "sham"):
                key = f"{radius}/{int(reverse)}/{arm}"
                data[key] = trial(radius, reverse, arm)
                print(key, flush=True)
    encoded = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not dest.exists():
        dest.write_bytes(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == encoded


if __name__ == "__main__":
    main()
