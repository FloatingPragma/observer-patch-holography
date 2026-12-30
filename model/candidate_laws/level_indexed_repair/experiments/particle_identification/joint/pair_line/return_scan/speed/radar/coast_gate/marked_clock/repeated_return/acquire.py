"""Illuminate the same optically filled X through J until every working door returns."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = next(p for p in HERE.parents if p.name == "particle_identification")
OPT = PI / "energy/rest_pair/optical_x"
TRAP = run_path(str(OPT / "capture.py"))
ASSAY = run_path(str(OPT / "two_analysers/acquire.py"))
CHARGE = run_path(str(OPT / "two_analysers/charge.py"))
GATE = run_path(str(HERE.parents[1] / "acquire.py"))
NATIVE = GATE["DRIVE"]
J, X = GATE["J"], TRAP["X"]
B, C, D, R = 32670739, 32676879, 32676894, 32676866
EXITS = (B, C, D, R)
SITES = (J, X, *EXITS)
CYCLES = 32


def copy_bank(parent, ids):
    b = GATE["FORK"](parent)
    used = b.credit + b.debit
    capacities = used + 10
    for u in SITES:
        capacities[ids[u]] += 20 * CYCLES
    b.start = np.r_[np.int64(0), np.cumsum(capacities)]
    b.tape = np.zeros(int(b.start[-1]), dtype=np.uint8)
    for i in np.flatnonzero(used):
        off = b.start[i]
        b.tape[off : off + used[i]] = parent.words(i)
    return b


class Exposure:
    def __init__(self, parent, ids):
        self.b = copy_bank(parent, ids)
        self.ids = ids
        self.names = {i: u for u, i in ids.items()}
        self.core = [ids[u] for u in (J, X)]
        self.counters = {ids[u] for u in EXITS}
        self.view = NATIVE["View"](
            *(getattr(self.b, k).ctypes.data for k in NATIVE["FIELDS"])
        )
        self.advance = NATIVE["native"]().advance

    def park(self, u):
        b, i = self.b, self.ids[u]
        assert b.stock[i] > 0
        b.stock[i] -= 1
        b.stock[b.a.sink] += 1

    def grant(self, payer, intercept=False, rescue=0):
        """One settled admission. Only actual receipts trigger the collector."""
        b = self.b
        assert b.settled
        b.stock[self.ids[payer]] += 1
        b.progress[1] = 0
        tickets, custody = [], []
        for _ in range(18):
            previous = [int(b.debit[i]) for i in self.core]
            err = self.advance(
                ctypes.byref(self.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
            )
            if err:
                raise RuntimeError(f"Native service error {err}")
            for h, old in zip(self.core, previous, strict=True):
                if int(b.debit[h]) == old:
                    continue
                assert b.debit[h] == old + 1
                send = int(b.words(h)[-1])
                v = int(b.near[h, send % 8])
                got = int(b.words(v)[-1])
                assert 3 <= got % 8 < 6 and int(b.priority[v, got % 8 - 3]) == h
                a, dest = self.names[h], self.names[v]
                tickets.append([a, dest, send, got, int(b.debit[h]), int(b.credit[v])])
                if v in self.counters or (intercept and (a, dest) == (X, J)):
                    n = int(b.stock[v])
                    self.park(dest)
                    custody.append([len(tickets), dest, n])
                    if intercept and (a, dest) == (X, J) and rescue:
                        b.stock[v] += rescue
            if b.settled:
                break
        assert b.settled
        return dict(tickets=tickets, parked=custody)

    def local(self):
        b = self.b
        return {
            str(u): [
                int(b.stock[self.ids[u]]),
                int(b.hand[self.ids[u]]),
                int(b.debit[self.ids[u]]),
                int(b.credit[self.ids[u]]),
            ]
            for u in SITES
        }


def run(width, sense, trap):
    if trap:
        original, ids, launch = TRAP["mounted"](width, sense, "flight", X)
    else:
        original, ids = GATE["cut"](width, sense, "mirror")
        launch = {"earlier_panel": f"{sense}/16/mirror/pilot/0"}
    names = {i: u for u, i in ids.items()}
    assert tuple(names[int(v)] for v in original.near[ids[J]]) == (B, C, X)
    assert tuple(names[int(v)] for v in original.near[ids[X]]) == (J, D, R)
    assert original.stock[ids[X]] == original.stock[ids[J]] == 1
    assert original.hand[ids[X]] == 0 and not original.mask.any()
    ex = Exposure(original, ids)
    first = ex.local()
    b = ex.b
    initial_sink = int(b.stock[b.a.sink])
    panels, probes = [], {}
    cut_receipts = 0
    first_return = None

    def work():
        cp = GATE["FORK"](b)
        return ASSAY["meter"](cp, ids, names, (1, 1))

    def signed():
        return {
            str(u): [int(b.stock[ids[u]]), int(b.hand[ids[u]])]
            for u in CHARGE["WORKERS"]
        }

    initial_work = work() if trap else None
    initial_signed = signed()
    if trap:
        assert CHARGE["check"](initial_signed) == -3
    for shot in range(8 * CYCLES):
        if first_return is None and b.hand[ids[J]] == 2:
            # The first arriving pulse can give a true return, be intercepted,
            # or be intercepted and replaced with one new local grant at J.
            matched = {}
            for mode, rescue in (("free", 0), ("held", 0), ("replaced", 1)):
                copy = Exposure(b, ids)
                matched[mode] = copy.grant(J, intercept=mode != "free", rescue=rescue)
            vacant = Exposure(b, ids)
            vacant.park(X)
            matched["vacant"] = vacant.grant(J)
            first_return = matched
        entry = ex.grant(J)
        panels.append(entry)
        exchanges = [(a, b) for a, b, *_ in entry["tickets"]]
        if (J, X) in exchanges:
            cut_receipts += 1
            if cut_receipts in (1, 2, 3, 3 * CYCLES):
                cp = Exposure(b, ids)
                probes[str(cut_receipts)] = cp.grant(X)
        if (shot + 1) % 8 == 0:
            assert np.array_equal(b.stock[:-1], original.stock[:-1])
            assert np.array_equal(b.hand, original.hand)
            assert b.stock[b.a.sink] == initial_sink + shot + 1
    assert cut_receipts == CYCLES * 3 and first_return is not None
    assert np.flatnonzero(
        (b.debit != original.debit) | (b.credit != original.credit)
    ).tolist() == sorted(ids[u] for u in SITES)
    assert not b.page.any() and np.array_equal(b.known, original.known)
    final_work = work() if trap else None
    assert initial_work == final_work and signed() == initial_signed
    charts = {
        str(u): [
            [names.get(int(v)) for v in array[ids[u]]] for array in (b.near, b.priority)
        ]
        for u in SITES
    }
    return dict(
        launch=launch,
        first=first,
        final=ex.local(),
        charts=charts,
        shots=panels,
        first_return=first_return,
        probes=probes,
        workers=initial_signed,
        work_before=initial_work,
        work_after=final_work,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    records = {}
    for name, widths in (("work", (3, 4)), ("coast", (8, 9))):
        for sense in (-1, 1):
            narrow, wide = (run(w, sense, name == "work") for w in widths)
            assert narrow == wide
            records[f"{name}/{sense}"] = wide
            print(f"{name} {sense:+} both collars reproduced 32 cycles", flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
