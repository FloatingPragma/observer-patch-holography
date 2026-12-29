"""Two physical label donors, two hits, two outlet receipts on the paid ring packet."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
S = LAB["S"]
counts, delta, mounted = (LAB[k] for k in ("counts", "delta", "mounted"))
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
MENU = (
    "first-A",
    "first-hit",
    "together",
    "early-exit",
    "local-hit",
    "seeded-local-hit",
    "local-carrier",
)
INKS = {"plain": (0, 0, 0), "red": (1, 2, 4), "swap": (4, 1, 2)}


def acquire(width):
    mesh, ids, old = LAB["OLD"]["LAB"]["setup"](202, width)
    sites = old["sites"]
    ring = sites[:6]
    s, a, x, y = ring[5], ring[0], ring[1], ring[2]
    rs, ra, rim = sites[11], sites[6], sites[7]
    prev = ring[4]
    names = {i: u for u, i in ids.items()}

    def fund(bank, workers):
        jj = [ids[h] for h in workers]
        cp = S.reserve(bank, jj)
        S.advance_reserved(cp, jj, limit=0)
        return cp

    def step(bank, u):
        assert mounted(bank, [ids[u]]) == 0

    def natural(bank, test):
        while not test():
            assert not bank.settled, (
                priority,
                guide,
                side,
                mode,
                ink,
                bank.debit[ids[x]],
                bank.credit[ids[x]],
            )
            bank.advance(limit=1)

    def pages(bank):
        result = {}
        for h in (s, a, x, y, rim):
            page = {}
            for j, pair in enumerate(PAIRS):
                entry = int(bank.page[ids[h], j])
                if entry:
                    time, site = divmod(entry, 1 << 32)
                    page[str(pair)] = [names[site - 1], time]
            result[str(h)] = page
        return result

    charts, rows = {}, {}
    for priority in (0, 1):
        order = mesh.priority.copy()
        if priority:
            for i, payers in enumerate(order):
                permitted = [int(v) for v in payers if v >= 0][::-1]
                order[i] = permitted + [-1] * (3 - len(permitted))
        chart = {}

        def book(bank, oldcounts):
            words = delta(bank, oldcounts)
            for k in words:
                u = int(k)
                chart[k] = [
                    list(S.chart(u)),
                    [names[int(v)] for v in order[ids[u]] if v >= 0],
                ]
            return words

        for guide in (0, 1):
            for side in ("ring", "rim"):
                hitter = y if side == "ring" else rim
                for mode in MENU:
                    for ink, marks in INKS.items():
                        stock = np.zeros_like(mesh.stock)
                        stock[[ids[h] for h in sites[:12]]] = 1
                        stock[[ids[h] for h in (s, rs, ra, prev)]] = 0
                        hands = np.zeros_like(mesh.hand)
                        hands[[ids[h] for h in sites[:12]]] = old["initial"]
                        for u, v in (
                            (a, ra),
                            (s, rs),
                            (x, (y, rim)[guide]),
                            (y, x),
                            (rim, x),
                        ):
                            hands[ids[u]] = S.chart(u).index(v)
                        mask = np.zeros_like(mesh.mask)
                        for h, m in zip((s, y, rim), marks, strict=True):
                            mask[ids[h]] = m
                        if mode == "seeded-local-hit":
                            mask[ids[x]] = mask[ids[hitter]]
                        cold = S.Settlement(
                            replace(
                                mesh, stock=stock, hand=hands, mask=mask, priority=order
                            )
                        ).advance()
                        local_carrier = mode == "local-carrier"
                        bank = fund(
                            cold, [ra, s, rs, prev] if local_carrier else [a, a, s, s]
                        )
                        if not local_carrier:
                            for payer in (a, a, s, s):
                                step(bank, payer)
                        before = counts(bank)
                        bank.advance()
                        assert bank.settled and not book(bank, before)
                        prep = book(bank, counts(cold))
                        start = counts(bank)
                        bank = fund(bank, [x] if local_carrier else [s])
                        if not local_carrier:
                            natural(bank, lambda: int(bank.credit[ids[a]]) > 0)
                        approach = book(bank, start)
                        stim = counts(bank)
                        if mode in ("local-hit", "seeded-local-hit"):
                            step(bank, a)
                            bank = fund(bank, [x])
                        elif local_carrier:
                            bank = fund(bank, [hitter])
                            step(bank, hitter)
                        elif mode == "together":
                            bank = fund(bank, [hitter])
                            natural(bank, lambda: int(bank.credit[ids[x]]) == 2)
                        elif mode == "early-exit":
                            step(bank, a)
                            step(bank, x)
                            bank = fund(bank, [hitter])
                            step(bank, hitter)
                        else:
                            bank = fund(bank, [hitter])
                            for payer in (
                                (a, hitter) if mode == "first-A" else (hitter, a)
                            ):
                                step(bank, payer)
                        intake = book(bank, stim)
                        joint_pages = pages(bank)
                        clocks = [int(bank.credit[ids[x]]), int(bank.debit[ids[x]])]
                        out = counts(bank)
                        if mode == "early-exit":
                            # Keep the first payee from echoing before the second enrolled X payout.
                            step(bank, x)
                        else:
                            natural(bank, lambda: int(bank.debit[ids[x]]) == 2)
                        emission = book(bank, out)
                        final_pages = pages(bank)
                        bank.advance()
                        assert bank.settled
                        rows[f"{priority}/{guide}/{side}/{mode}/{ink}"] = dict(
                            prep=prep,
                            approach=approach,
                            intake=intake,
                            out=emission,
                            clock=clocks,
                            early_pages=joint_pages,
                            pages=final_pages,
                            clear=book(bank, start),
                        )
        charts[str(priority)] = chart
    return dict(sites=sites, charts=charts, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("168 marked, swapped and unmarked exposures match on both collars.")
