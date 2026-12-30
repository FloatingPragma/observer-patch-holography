"""Pass guarded source pages from each certified output through one shared analyzer."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
S, LAB = P["S"], P["LAB"]
A, B = P["A"], P["B"]
load = P["load"]


def acquire(width, reverse):
    mounting = load(HERE.parent / "releases.json.gz")
    original = load(P["SOURCE"]["PAIR"] / "books.json.gz")
    sites = original["sites"]
    ring, rim = sites[:6], sites[6:12]
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    ix = [ids[u] for u in ring]
    if reverse:
        priority = mesh.priority.copy()
        priority[ix] = priority[ix, ::-1]
        mesh = replace(mesh, priority=priority)
    hands = np.zeros_like(mesh.hand)
    live = np.zeros_like(mesh.stock)
    live[ix] = 1
    for path in mounting["paths"]:
        for u, v in zip(path, path[1:]):
            hands[ids[u]] = S.chart(u).index(v)
            if u not in rim:
                live[ids[u]] = 1
    hands[ids[A]] = S.chart(A).index(B)
    hands[ids[B]] = S.chart(B).index(A)
    watch = list(map(int, mounting["chart"]))

    def funded(bank, grants):
        locals_ = [ids[h] for h in grants]
        child = S.reserve(bank, locals_)
        S.advance_reserved(child, locals_)
        assert child.settled and not child.stock[mesh.sink]
        return child

    def page(bank, u):
        code = int(bank.page[ids[u], 0])
        if not code:
            return None
        local = (code & 0xFFFFFFFF) - 1
        return [int(2 * mesh.names[local // 2] + local % 2), code >> 32]

    def words(bank, prior=None):
        view = {}
        for u in watch:
            first = int(prior.credit[ids[u]] + prior.debit[ids[u]]) if prior else 0
            tape = bank.words(ids[u])[first:]
            if len(tape):
                view[str(u)] = tape.tobytes().hex()
        return view

    def draw(bank, stops):
        field = funded(bank, [B, B])
        payments = []
        for i in stops:
            one = funded(field, [rim[i]])
            payments.append(
                dict(
                    route=words(one, field),
                    analyzer=page(one, A),
                    recipient=page(one, 33358352),
                )
            )
        return dict(
            science=words(bank),
            caught=[page(bank, rim[i]) for i in stops],
            field=words(field, bank),
            payments=payments,
        )

    cases, singles, solo_menu = {}, {}, {}
    for n, setting in enumerate(product(range(3), repeat=6)):
        hands[ix] = setting
        for a in range(3):
            mark = np.zeros_like(mesh.mask)
            mark[[ids[u] for u in rim]] = 4
            mark[ix[a]], mark[ix[a + 3]] = 1, 2

            def settled(order):
                stock = live.copy()
                funded_sources = {
                    "joint": [a, a + 3],
                    "ab": [a],
                    "ba": [a + 3],
                    "solo_a": [a],
                    "solo_b": [a + 3],
                }[order]
                stock[[ix[i] for i in funded_sources]] += 1
                bank = S.Settlement(
                    replace(mesh, stock=stock, hand=hands.copy(), mask=mark)
                ).advance()
                assert bank.settled
                if order in ("ab", "ba"):
                    bank = funded(bank, [ring[a + 3 if order == "ab" else a]])
                return bank

            for order, home in (("solo_a", a), ("solo_b", a + 3)):
                one = settled(order)
                (stop,) = [i for i, h in enumerate(rim) if len(one.words(ids[h]))]
                stamp = page(one, rim[stop])
                key = f"{n}/{home}"
                solo_menu[key] = [stop, int(one.words(ids[rim[stop]])[0]), stamp]
                if stamp == [ring[stop], 2]:
                    singles[key] = draw(one, [stop])
            both = settled("joint")
            ends = [i for i, u in enumerate(rim) if len(both.words(ids[u]))]
            left, right = ends
            if (right - left) % 6 not in (1, 5) or any(
                page(both, rim[i]) != [ring[i], 2] for i in ends
            ):
                continue
            arms = {}
            for order in ("joint", "ab", "ba", "solo_a", "solo_b"):
                bank = both if order == "joint" else settled(order)
                stops = [i for i, u in enumerate(rim) if len(bank.words(ids[u]))]
                assert len(stops) == (1 if order.startswith("solo") else 2)
                if len(stops) == 2:
                    assert stops == ends
                arms[order] = draw(bank, stops)
            cases[f"{n}/{a}"] = arms
    return dict(pairs=cases, singles=singles, solo_menu=solo_menu)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    doc = {}
    for name, setting in (("original", False), ("reverse", True)):
        doc[name] = acquire(8, setting)
        assert doc[name] == acquire(10, setting)
    raw = json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()
    fn = HERE / "reports.json.gz"
    if sys.argv[1:]:
        with fn.open("xb") as fp:
            fp.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(fn.read_bytes()) == raw
    print(
        "Replayed certified pairs and staggered controls at both priorities and collars."
    )
