"""Apply two marked native probes to an occupied trap on a dated return."""

import argparse
import ctypes
from dataclasses import replace
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE.parent / "acquire.py"))
REGISTERS = "stock hand sent credit debit mask page offer ack known front direct progress first".split()


@cache
def opening(reverse, muted):
    a = lab["opening"](reverse).a
    hand, stock, mask = a.hand.copy(), a.stock.copy(), np.zeros_like(a.mask)
    for u, v in ((0, 7), (5, 0), (16, 7)):
        hand[u] = list(a.near[u]).index(v)
    stock[5] = 1
    mask[18], mask[5], mask[16] = 0 if muted else 1, 2, 4
    return lab["Settlement"](replace(a, hand=hand, stock=stock, mask=mask)).advance()


def shoot(reverse, wait, order, mode):
    base = opening(reverse, mode == "muted")
    dose = {"double": 7, "substitute": 1, "blank": 0}.get(mode, 4)
    grants = {3: 39, 5: 1, 16: 1}
    if dose:
        grants[18] = dose
    if mode == "substitute":
        grants[7] = 1
    b = lab["reserve"](base, grants)
    v = lab["View"](*(getattr(b, f).ctypes.data for f in lab["FIELDS"]))

    def request(u):
        h = ctypes.c_int32(u)
        return lab["native"]().mounted(ctypes.byref(v), b.a.sink, b.a.bea,
                                        b.front.shape[1], ctypes.byref(h), 1)

    def pay(u, n=1):
        for _ in range(n):
            assert request(u) == 0

    def fund(u, n):
        lab["advance_reserved"](b, {u: n}, limit=0)

    fund(3, 39)
    pay(3, 3 * (13-wait))
    if dose:
        fund(18, dose)
        if mode == "substitute":
            fund(7, 1)
        pay(18, dose)
        pay(7)
    pay(3, 3 * wait)
    # No new scientific event at 7 between the acknowledgement and this cut.
    digest = sha256()
    for f in REGISTERS:
        arr = getattr(b, f)
        digest.update(f.encode() + str(arr.shape).encode() + arr.tobytes())
    other_books = sha256(b.tape[b.start[1]:].tobytes()).hexdigest()
    stock_at_cut = int(b.stock[7])
    pay(0)  # pilot back to 7

    def via_zero():
        fund(5, 1)
        pay(5)
        pay(0, 3)

    def direct():
        fund(16, 1)
        pay(16)

    for route in ((via_zero, direct) if order == "0-first" else (direct, via_zero)):
        route()
    end = int(b.credit[7] + b.debit[7])
    source_read = dict(
        history=list(b.journal(7)), pages=b.page[7].tolist(), known=b.known[7].tolist(),
        stock=int(b.stock[7]), mask=int(b.mask[7]), hand=int(b.hand[7]),
    )
    # Continue on this same run. Count all issues down to the first refusal.
    withdrawals = 0
    status = request(7)
    while status == 0:
        withdrawals += 1
        status = request(7)
    assert int(b.stock[7]) == 1 and status == 8
    changed = np.flatnonzero(b.credit + b.debit)
    return dict(
        wait=wait, order=order, mode=mode, liveDigest=digest.hexdigest(), otherBooksDigest=other_books,
        stockAtPilot=stock_at_cut, probeEnd=end, trap=source_read, withdrawals=withdrawals,
        pagesAt16=b.page[16].tolist(), books={str(u): b.words(u).tobytes().hex() for u in changed},
        grants=[[u, t, list(ns)] for (u, t), ns in b.funding_log.items()],
    )


def acquire():
    panels = []
    for reverse in (False, True):
        shots = []
        for mode, waits in (("science", range(14)), ("muted", [0, 6, 13]),
                            ("substitute", [6]), ("double", [6]), ("blank", [6])):
            for wait in waits:
                for order in ("0-first", "16-first"):
                    shots.append(shoot(reverse, wait, order, mode))
        a = opening(reverse, False).a
        ids = sorted({int(u) for shot in shots for u in shot["books"]})
        roster = {str(u): dict(doors=a.near[u].tolist(), priority=a.priority[u].tolist(),
                               stock=int(a.stock[u]), hand=int(a.hand[u]), mask=int(a.mask[u]))
                  for u in ids}
        panels.append(dict(reverse=reverse, roster=roster, shots=shots))
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both probe orders and all storage controls reproduced on both priorities.")
