"""Pay a controlled branch rotation between the emission and its next service."""
from dataclasses import replace
from functools import cache
from itertools import product
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE.parent / "opaque_arm/acquire.py"))
LAB, BENCH = PREVIOUS["LAB"], PREVIOUS["BENCH"]
peers, words = PREVIOUS["peers"], PREVIOUS["words"]
GATE, SOURCE, FIRST = 2011, 1940, 2035
DRIVE = (2004, 2014, 1994)
CLOSE = {1601: 160, 1986: 2009, 1992: 1999}
ORIGINAL = json.loads(gzip.decompress((HERE.parent / "opaque_arm/books.json.gz").read_bytes()))
GUIDE = set().union(*(
    set(map(int, ORIGINAL["cases"][f"{sector}/{sense}/3/0"]["science"]))
    for sector, sense in product((2, 4), (-1, 1))
))


@cache
def bench(width, sector, sense):
    return BENCH["base"](width, sector, sense)


def shot(width, sector, sense, k, mode, emit, tag):
    mesh, loc, _, base_hand = bench(width, sector, sense)
    stock = np.zeros_like(mesh.stock)
    for u in GUIDE - {160, 167}:
        stock[loc(u)] = 1
    assert tuple(peers(GATE)) == DRIVE and base_hand[loc(GATE)] == 0
    for u in DRIVE:
        stock[loc(u)] = 0
    stock[loc(162)] = 1
    hand, labels = base_hand.copy(), np.zeros_like(mesh.mask)
    hand[loc(2014)] = peers(2014).index(2009)
    hand[loc(162)] = peers(162).index(185)
    for u, v in CLOSE.items():
        assert stock[loc(u)] == stock[loc(v)] == 0
        hand[loc(u)] = peers(u).index(v)
    if mode == "preset":
        hand[loc(GATE)] = k % 3
    labels[loc(SOURCE)] = int(tag)
    cold = LAB["Settlement"](replace(mesh, stock=stock, hand=hand, mask=labels)).advance()
    assert cold.settled and not words(cold)
    admission = (162, SOURCE if emit else 189)
    funds = [loc(u) for u in admission]
    bank = LAB["reserve"](cold, funds)
    LAB["advance_reserved"](bank, funds, limit=0)
    while not bank.credit[loc(185)]:
        bank.advance(limit=1)
    assert bank.credit[loc(FIRST)] == int(emit) and bank.debit[loc(FIRST)] == 0
    before = words(bank)
    driven = [GATE] * k + list(DRIVE[k:]) if mode == "paid" else list(DRIVE)
    funds = [loc(u) for u in driven]
    bank = LAB["reserve"](bank, funds)
    LAB["advance_reserved"](bank, funds, limit=0)
    if mode == "paid":
        for _ in range(k):
            assert LAB["attempt"](bank, loc(GATE))
    assert all(bank.stock[loc(u)] == 1 for u in (*DRIVE, GATE))
    assert bank.hand[loc(GATE)] == k % 3
    after = words(bank)
    bank.advance()
    assert bank.settled and not bank.stock[mesh.sink]
    science = words(bank)
    assert all(not bank.credit[loc(u)] and not bank.debit[loc(u)] for u in CLOSE)
    close_funds = {loc(u): 2 for u in CLOSE}
    child = LAB["reserve"](bank, close_funds)
    LAB["advance_reserved"](child, close_funds, limit=0)
    for u in CLOSE:
        assert LAB["attempt"](child, loc(u))
    return dict(admission=admission, drive=driven, before=before, after=after,
                science=science, closed=words(child))


def acquire(width):
    rows, roster = {}, {}
    for args in product((2, 4), (-1, 1), range(4), ("paid", "preset"), (0, 1), (0, 1)):
        row = shot(width, *args)
        rows["/".join(map(str, args))] = row
        for u in row["closed"]:
            roster[u] = peers(int(u))
    return dict(rows=rows, roster=roster)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 128 post-emission interventions and controls match on physical collars 15 and 16.")
