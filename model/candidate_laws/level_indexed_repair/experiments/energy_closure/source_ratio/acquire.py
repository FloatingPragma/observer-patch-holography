"""Price a source and its antipodal incident work before collection on the same shot."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[2]
PAIR = (
    CANDIDATE
    / "experiments/particle_identification/photon/static_response/target_work/paired_releases"
)
P = run_path(str(PAIR / "two_branches/acquire.py"))
S = P["S"]
mounted = P["PROBE"]["mounted"]
RING, RIM = P["RING"], P["RIM"]


class Book:
    def __init__(self, bank, local):
        self.bank = bank
        self.local = local
        self.cut = bank.credit + bank.debit
        self.ops = []

    def fund(self, u, count):
        if count:
            j = self.local[u]
            self.ops.append(
                ["grant", u, int(self.bank.debit[j] + self.bank.credit[j]), count]
            )
            S.advance_reserved(self.bank, {j: count}, limit=0)

    def try_one(self, u):
        j = self.local[u]
        date = int(self.bank.credit[j] + self.bank.debit[j])
        status = mounted(self.bank, [j])
        assert status in (0, 8)
        self.ops.append(["paid" if not status else "refused", u, date])
        return status == 0

    def segment(self):
        b = self.bank
        raw = {
            str(i): b.words(j)[self.cut[j] :].tobytes().hex()
            for i, j in enumerate(self.local)
            if b.credit[j] + b.debit[j] != self.cut[j]
        }
        assert sum(len(t) // 2 for t in raw.values()) == int(
            (b.credit + b.debit - self.cut).sum()
        )
        panel = dict(ops=self.ops, words=raw)
        self.cut = b.credit + b.debit
        self.ops = []
        return panel

    def quote(self, orders):
        q = Book(S.reserve(self.bank, {}), self.local)
        for u, jobs in orders:
            for _ in range(jobs):
                while not q.try_one(u):
                    q.fund(u, 1)
        return q.segment()


def stage(b):
    b.fund(5, 2)
    assert b.try_one(5) and b.try_one(5)
    assert not b.try_one(5)
    assert b.try_one(0) and b.try_one(0)
    got = b.try_one(0)
    assert b.try_one(5) == got
    return b.segment()


def release(b):
    # Permit each of the six ring workers. The exterior buyers hold all receipts.
    while True:
        success = [b.try_one(i) for i in range(6)]
        if not any(success):
            break
    return b.segment()


def run(mesh, ids, sites, opening, mode):
    local = [ids[u] for u in sites]
    hand = np.zeros_like(mesh.hand)
    hand[local[:6]] = opening
    for i, u in enumerate(RIM):
        hand[local[6 + i]] = S.chart(u).index(sites[12 + 2 * i])
    stock = np.zeros_like(mesh.stock)
    stock[local[:6]] = 1
    bank = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    bank = S.reserve(bank, {j: 32 for j in local[:12]})
    b = Book(bank, local)
    source_quote = [(0, 6)]
    inputs = [(1, 3), (4, 3)]
    till = [(6, 1), (11, 1)]
    buyers = [(u, 6) for u in range(6, 12)]
    exposures = {
        "blank": [(0, 0)],
        "low": [(2, 1)],
        "high": [(4, 2)],
        "missing": [(3, 2)],
        "repaired": [(3, 2)],
        "two_lows": [(2, 1), (2, 1)],
    }
    runs = []
    for amount, cycles in exposures[mode]:
        b.fund(0, amount)
        admission = b.segment()
        bought = b.quote(source_quote)
        stages = [stage(b) for _ in range(cycles)]
        after_gap = None
        if mode == "repaired":
            after_gap = dict(arms=b.quote(inputs), side=b.quote(till))
            b.fund(0, 1)
            assert b.try_one(0) and b.try_one(5)
            after_gap["resolution"] = b.segment()
        arms = b.quote(inputs)
        side = b.quote(till)
        before = b.quote(buyers)
        flight = release(b)
        after = b.quote(buyers)
        runs.append(
            dict(
                admission=admission,
                bought=bought,
                stages=stages,
                gap=after_gap,
                arms=arms,
                side=side,
                before=before,
                flight=flight,
                after=after,
            )
        )
    return runs


def acquire(width):
    mesh, ids, _ = P["LAB"]["apparatus"](width)
    outside = [v for u, t in zip(RING, RIM, strict=True) for v in S.chart(t) if v != u]
    sites = [*RING, *RIM, *outside]
    names = {j: v for v, j in ids.items()}
    chart = {
        i: [
            [sites.index(v) if v in sites else None for v in S.chart(u)],
            [
                sites.index(v) if v in sites else None
                for v in (names[int(j)] for j in mesh.priority[ids[u]] if j >= 0)
            ],
        ]
        for i, u in enumerate(sites)
    }
    layouts = {"straight": [0, 1, 1, 1, 1, 0], "inward": [0, 0, 1, 1, 2, 0]}
    arms = {
        f"{place}/{mode}": run(mesh, ids, sites, opening, mode)
        for place, opening in layouts.items()
        for mode in ("blank", "low", "high", "missing", "repaired", "two_lows")
    }
    return dict(sites=sites, chart=chart, layouts=layouts, arms=arms)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Native source bids, withheld grant, repair, antipodal inlets and final work reproduce on both collars."
    )
