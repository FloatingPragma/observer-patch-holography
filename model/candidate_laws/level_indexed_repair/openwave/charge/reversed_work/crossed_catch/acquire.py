"""Acquire the contact journals in PLAN.md with the ordinary mounted native service."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OPT = (
    HERE.parents[3]
    / "experiments/particle_identification/energy/rest_pair/optical_x/two_analysers"
)
SCI = run_path(str(OPT / "acquire.py"))
NATIVE = SCI["NATIVE"]
peers = SCI["BOARD"]["peers"]
X, L, D, R, OUTER = 32676889, 32676876, 32676894, 32676866, 32670725
SITES = sorted({X, L, D, R, OUTER} | {v for u in (X, L, R, OUTER) for v in peers(u)})


def opening(width, sense, preset):
    def prepare(mesh, ids):
        stock, hand = mesh.stock.copy(), mesh.hand.copy()
        for u, v in ((R, OUTER), (OUTER, R)):
            stock[ids[u]] = 0
            hand[ids[u]] = (peers(u).index(v) + int(preset == u)) % 3
        return replace(mesh, stock=stock, hand=hand)

    return SCI["caught"](width, sense, 1, 0, 0, prepare)


class Assay:
    def __init__(self, parent, ids):
        self.b = NATIVE["fork"](parent)
        self.ids = ids
        self.events = []
        self.prefix = self.b.credit + self.b.debit
        self.view = NATIVE["View"](
            *(getattr(self.b, k).ctypes.data for k in NATIVE["FIELDS"])
        )

    def act(self, *ops):
        data = np.array(ops, dtype=np.int32)
        return NATIVE["native"]().mounted(
            ctypes.byref(self.view),
            self.b.a.sink,
            self.b.a.bea,
            self.b.front.shape[1],
            data.ctypes.data,
            len(data),
        )

    def fund(self, u, n=1):
        assert self.act(-self.ids[u] - 1, n) == 0
        self.events.append(["grant", u, n])

    def offer(self, u):
        i = self.ids[u]
        v = peers(u)[int(self.b.hand[i])]
        j = self.ids[v]
        assert int(self.b.near[i, self.b.hand[i]]) == j
        ret = self.act(i)
        if ret == 8:
            self.events.append(["refused", u])
            return None
        assert ret == 0
        self.events.append(["paid", u, v])
        return v

    def buy(self, u):
        v = self.offer(u)
        if v is None:
            self.fund(u)
            v = self.offer(u)
        assert v is not None
        return v

    def report(self):
        books = {
            str(u): self.b.words(self.ids[u])[self.prefix[self.ids[u]] :]
            .tobytes()
            .hex()
            for u in SITES
            if self.b.credit[self.ids[u]] + self.b.debit[self.ids[u]]
            != self.prefix[self.ids[u]]
        }
        assert sum(len(bytes.fromhex(w)) for w in books.values()) == 2 * sum(
            e[0] == "paid" for e in self.events
        )
        return dict(events=self.events, books=books)


def sample(bank, ids, u):
    arm = Assay(bank, ids)
    arm.buy(u)
    return arm.report()


def exposure(start, ids, late, sender, mode):
    arm = Assay(start, ids)
    arm.fund(L, 2)
    arm.fund(X)
    arm.offer(L)
    if late:
        arm.offer(L)
    arm.offer(X)
    arm.offer(L)
    arm.offer(X)
    probe = sample(arm.b, ids, X)
    probe_end = len(arm.events)
    if mode == "preset":
        arm.fund(OUTER)
        arm.fund(R)
    else:
        arm.fund(sender, 2)
        arm.offer(sender)
    source = sample(arm.b, ids, R)
    source_end = len(arm.events)
    arm.fund(X)
    arm.offer(X)
    if mode != "blocked":
        arm.offer(R)
    bill_start = len(arm.events)
    for _ in range(3):
        arm.buy(X)
    return arm.report() | dict(
        cuts=[probe_end, source_end, bill_start], probe=probe, source=source
    )


def acquire(width):
    rows = {}
    for sense in (1, -1):
        for preset in (None, R, OUTER):
            bank, ids, names = opening(width, sense, preset)
            opening_books = {str(u): bank.words(ids[u]).tobytes().hex() for u in SITES}
            chart = {
                str(u): [
                    list(peers(u)),
                    [names.get(int(v)) for v in bank.priority[ids[u]]],
                ]
                for u in SITES
            }
            for sender in (R, OUTER) if preset is None else (preset,):
                for mode in ("crossed", "blocked") if preset is None else ("preset",):
                    for late in (False, True):
                        name = f"{sense}/{int(late)}/{sender}/{mode}"
                        row = exposure(bank, ids, late, sender, mode)
                        rows[name] = row | dict(opening=opening_books, chart=chart)
        print("Measured", width, sense, flush=True)
    return rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    rows = acquire(3)
    assert rows == acquire(4)
    raw = json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
