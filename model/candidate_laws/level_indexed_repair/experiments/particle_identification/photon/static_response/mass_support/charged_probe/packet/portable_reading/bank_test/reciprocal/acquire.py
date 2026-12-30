"""Close reciprocal three-door purchases at the two bank catchers."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[2] / "acquire.py"))
S, counts, delta, mounted = (LAB[k] for k in ("S", "counts", "delta", "mounted"))


def shoot(width):
    mesh, ids, original = LAB["OLD"]["LAB"]["setup"](202, width)
    names = {j: h for h, j in ids.items()}
    sites = original["sites"]
    x, y, z = sites[3:6]
    w = sites[10]
    chart, cases = {}, {}

    def book(bank, old):
        changed = delta(bank, old)
        for key in changed:
            u = int(key)
            doors = [
                list(S.chart(u)),
                [names[int(j)] for j in mesh.priority[ids[u]] if j >= 0],
            ]
            assert chart.setdefault(key, doors) == doors
        return changed

    def fund(parent, grants):
        jobs = [ids[h] for h in grants]
        child = S.reserve(parent, jobs)
        S.advance_reserved(child, jobs, limit=0)
        return child

    def bid(bank, u):
        offers = []
        for n in (0, 1):
            trial = fund(bank, [u] * n)
            old = counts(trial)
            status = int(mounted(trial, [ids[u]]))
            offers.append([status, book(trial, old)])
            if status == 0:
                return offers
            assert status == 8 and not offers[-1][1]
        raise AssertionError("Unfilled reference station")

    def buy(bank, u):
        attempts = []
        while True:
            old = counts(bank)
            status = int(mounted(bank, [ids[u]]))
            attempts.append([status, book(bank, old)])
            if status == 0:
                return attempts
            assert status == 8 and len(attempts) == 1 and not attempts[-1][1]
            S.advance_reserved(bank, [ids[u]], limit=0)

    for c in sites[20:22]:
        for d in (h for h in S.chart(c) if h != w):
            edges = ((x, y), (z, y), (y, w), (w, c), (c, d), (d, c))
            stock = np.zeros_like(mesh.stock)
            hand = np.zeros_like(mesh.hand)
            for sender, receiver in edges:
                stock[ids[sender]] = 1
                hand[ids[sender]] = S.chart(sender).index(receiver)
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
            ).advance()
            assert cold.settled and not counts(cold).any()
            for source in ("blank", "X", "Z", "Y", "local"):
                route = {
                    "blank": [],
                    "X": [x, y, w, c],
                    "Z": [z, y, w, c],
                    "Y": [y, w, c],
                    "local": [c],
                }[source]
                bank = fund(cold, route[:1])
                trail = []
                for _ in route[1:]:
                    old = counts(bank)
                    debits = int(bank.debit.sum())
                    while int(bank.debit.sum()) == debits:
                        assert not bank.settled
                        bank.advance(limit=1)
                    assert int(bank.debit.sum()) == debits + 1
                    trail.append(book(bank, old))
                for reference in (0, 1):
                    tickets = [ids[d]] * reference
                    trial = S.reserve(
                        bank, tickets + [ids[u] for u in (c, d) for _ in range(3)]
                    )
                    S.advance_reserved(trial, tickets, limit=0)
                    opening = [bid(trial, u) for u in (c, d)]
                    sales = [buy(trial, u) for u in (c, d)]
                    echo = [bid(trial, u) for u in (c, d)]
                    sales.extend(buy(trial, u) for u in (d, d, c, c))
                    final = [bid(trial, u) for u in (c, d)]
                    cases[f"{c}/{d}/{source}/{reference}"] = dict(
                        launch=route[:1],
                        reference=[d] * reference,
                        trail=trail,
                        opening=opening,
                        sales=sales,
                        echo=echo,
                        final=final,
                    )
    return dict(chart=chart, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = shoot(4)
    assert data == shoot(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        f"{len(data['cases'])} reciprocal challenges identical on two Level 202 collars."
    )
