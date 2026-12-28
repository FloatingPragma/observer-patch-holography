"""Acquire the common work, timing, marker and returning-probe records."""

from dataclasses import replace
import gzip
import json
import sys

from layout import HERE, DONORS, apparatus, peers
from sphere202 import Settlement, front_opening
from continuation import reserve, advance_reserved


def run(radius, source, length, descending, marked, mode):
    a = apparatus()
    mesh, loc = front_opening(radius)
    stock, hand, priority, mask = (
        mesh.stock.copy(),
        mesh.hand.copy(),
        mesh.priority.copy(),
        mesh.mask.copy(),
    )

    def point(u, v):
        hand[loc(u)] = peers(u).index(v)

    for path in (a["photon"], a["joining"], a["pilot"][::-1]):
        for u, v in zip(path, path[1:]):
            point(u, v)
    for u, h in a["donor_hands"].items():
        hand[loc(u)] = h
    donor_sites = {u for p in a["matter"].values() for u in p}
    for u in donor_sites | ({160} if descending else set()):
        p = priority[loc(u)]
        assert (p >= 0).all()
        priority[loc(u)] = p[::-1].copy()
    if source:
        stock[loc(source)] += 1
        mask[loc(source)] = int(marked)
    stock[loc(162)] = 0
    stock[loc(160)] = int(mode in ("echo", "deposit"))
    point(160, 417 if mode == "echo" else 167)
    point(185, 162)
    if length:
        stock[loc(a["pilot"][length])] += 1
    bank = Settlement(
        replace(mesh, stock=stock, hand=hand, priority=priority, mask=mask)
    )
    if mode == "echo":
        # Stop after 320's first issue *following* its receipt from 417. It has
        # an earlier debit only in the optical arm, during the incoming flight.
        while not bank.credit[loc(160)]:
            assert bank.progress[0] < 35 and not bank.settled
            bank.advance(limit=1)
        count = int(bank.debit[loc(320)])
        while bank.debit[loc(320)] == count:
            assert bank.progress[0] < 36 and not bank.settled
            bank.advance(limit=1)
    else:
        bank.advance()
        assert bank.settled and not bank.credit[loc(185)] and not bank.debit[loc(185)]
        bank = reserve(bank, {loc(185): 1})
        advance_reserved(bank, {loc(185): 1}, limit=1)
        if not bank.debit[loc(185)]:
            bank.advance(limit=1)
        assert bank.debit[loc(185)] == 1
    assert not bank.page.any() and not bank.known.any()
    books = {}
    for i, h in enumerate(mesh.names):
        for lane in (0, 1):
            u = 2 * i + lane
            if bank.credit[u] or bank.debit[u]:
                books[str(2 * h + lane)] = bank.words(u).tobytes().hex()
    return books


def acquire():
    cases = {}

    def one(source, length, reverse=False, marked=False, mode="meter"):
        args = (source, length, reverse, marked, mode)
        name = f"{mode}/{source}/{length}/{int(reverse)}/{int(marked)}"
        cases[name] = run(16, *args)
        assert cases[name] == run(17, *args)

    for s in (1940, *DONORS):
        one(s, 0)
        one(s, 0, mode="echo")
        for r in (False, True):
            for n in (28, 30, 32):
                one(s, n, r)
            one(s, 30, r, True)
    for r in (False, True):
        for n in (28, 30, 32):
            one(0, n, r)
        one(0, 30, r, mode="deposit")
    one(0, 0)
    a = apparatus()
    sites = {int(u) for b in cases.values() for u in b}
    return dict(
        cases=cases,
        sides={u: peers(u) for u in sorted(sites)},
        descending=sorted({u for path in a["matter"].values() for u in path}),
        paths={k: v for k, v in a.items() if k != "donor_hands"},
    )


if __name__ == "__main__":
    result = acquire()
    payload = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if "--record" in sys.argv:
        out.write_bytes(gzip.compress(payload, mtime=0))
    else:
        assert gzip.decompress(out.read_bytes()) == payload
    print(
        f"Matched {len(result['cases'])} complete physical exposures on both collars."
    )
