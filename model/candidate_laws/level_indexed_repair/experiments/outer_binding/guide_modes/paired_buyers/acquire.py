"""Physically sell matched and remaining jobs from two mirrors' stored receipts."""

import argparse
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json

import numpy as np


def dump(path, value, record):
    raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    if record and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


def sell(b, buyers, mounted):
    # A pair is sold only after both signed jobs. A final unpaired payment stays usable.
    start = b.credit + b.debit
    refused = []
    pairs = 0
    while True:
        status = mounted(b, [buyers[0]])
        assert status in (0, 8)
        if status == 8:
            refused.append(0)
            break
        status = mounted(b, [buyers[1]])
        if status == 8:
            refused.append(1)
            break
        assert status == 0
        pairs += 1
    for i, u in enumerate(buyers):
        while True:
            status = mounted(b, [u])
            if status == 8:
                refused.append(i)
                break
            assert status == 0
    return pairs, refused, start


def run(level, guide, record, holdout=False):
    local = run_path(str(guide.parent / "local_work/acquire.py"))
    g = local["G"]
    m = g["prepare"](level, placement=1)
    path, sides = g["GUIDE"](m)
    hands = np.zeros_like(m.hand)
    for i, u in enumerate(path):
        hands[u] = (list(m.near[u]).index(sides[i][0]) + 1) % 3
    for r in (3, 4, 6):
        for i in (15 - r, 15 + r):
            u = sides[i][0]
            v = next(v for v in m.near[u] if v != path[i])
            hands[u] = (list(m.near[u]).index(v) + 1) % 3
    buyers = [sides[i][0] for i in (10, 20)]
    assert buyers[0] not in m.near[buyers[1]]
    assert set(m.near[buyers[0]]).isdisjoint(m.near[buyers[1]])
    assert not any(m.sink in m.near[u] for u in buyers)
    shape = run_path(str(Path(__file__).with_name("read.py")))["profiles"](guide)
    cases = {}
    roster = {int(v) for u in buyers for v in (u, *m.near[u])}
    f = run_path(str(Path(__file__).with_name("freeze.py")))
    masks = f["MASKS"] if holdout else {"1": (9, 21), "0": ()}
    library = {}
    free = {}
    for mask, occupied in masks.items():
        on = len(occupied) == 2
        tips = [sides[i][0] for i in occupied]
        workers = path + tips
        opening = np.zeros_like(m.stock)
        opening[workers] = 1
        cold = g["Settlement"](
            replace(m, stock=opening, hand=hands, mask=np.zeros_like(m.mask))
        ).advance()

        def bid(name, funding, drawn):
            # A fresh bank starts with an empty exterior. When drawn=False the only
            # funding is directly at the two buyers; no guide work is needed.
            bank = g["reserve"](cold, funding)
            g["advance_reserved"](bank, funding, limit=0)
            if drawn:
                while True:
                    tasks = [
                        u
                        for u in workers
                        for _ in range(min(3, int(bank.stock[u]) - 1))
                    ]
                    if not tasks:
                        break
                    assert local["mounted"](bank, tasks) == 0
            pre = local["words"](bank)
            counts = [int(bank.credit[u]) for u in buyers]
            pairs, refusals, start = sell(bank, buyers, local["mounted"])
            post = local["words"](bank, start)
            sold = [int(bank.debit[u]) for u in buyers]
            assert pairs == min(sold) and sold == [
                max(funding.get(u, 0) + c - 1, 0)
                for u, c in zip(buyers, counts, strict=True)
            ]
            cases[f"{mask}/{name}"] = dict(
                paid={u: n for u, n in funding.items() if n},
                science=pre,
                sales=post,
                refusals=refusals,
                pairs=pairs,
            )
            for u in pre:
                roster.add(int(u))
            print(
                level,
                mask,
                name,
                counts,
                sold,
                pairs,
                sum(sold) - 2 * pairs,
                flush=True,
            )
            return counts

        if holdout:
            for name, amounts in f["MIX"].items():
                fund = {path[9]: amounts[0], path[21]: amounts[1]}
                # Each independent free release ends at its first vacancy. Keep the
                # worker doors. Pooled captures can be compared with the held bank.
                rolling = hands.copy()
                flights = []
                for src, number in fund.items():
                    stock = opening.copy()
                    stock[src] += 1
                    for _ in range(number):
                        b = g["Settlement"](
                            replace(
                                m, stock=stock, hand=rolling, mask=np.zeros_like(m.mask)
                            )
                        ).advance()
                        assert b.settled
                        rolling = b.hand
                        book = tuple(
                            (int(u), b.words(u).tobytes().hex())
                            for u in np.flatnonzero(b.debit + b.credit)
                        )
                        flights.append(library.setdefault(book, len(library)))
                        for u, text in book:
                            roster.add(u)
                free[mask + "/" + name] = flights
                bid(name, fund, True)
            continue
        if on:
            bid("empty", {}, True)
        for name, turns in shape.items():
            d = dict(zip(path, turns, strict=True))
            for i, u in zip((9, 21), tips):
                d[u] = d[path[i]] // 3
            grants = {
                u: 3 * d[u] - sum(d.get(int(v), 0) for v in m.near[u]) for u in path
            }
            assert min(grants.values()) >= 0
            if not on:
                # The source funding is identical to the original mode preparation.
                for i in (9, 21):
                    grants[path[i]] -= turns[i] // 3
            counts = bid(name, grants, True)
            if on and name == "odd+1":
                bid("direct-odd", dict(zip(buyers, counts, strict=True)), False)
        for name, amounts in (
            ("left", (384, 0)),
            ("right", (0, 384)),
            ("two", (192, 192)),
        ):
            bid(name, dict(zip((path[9], path[21]), amounts, strict=True)), True)
    chart = {
        u: [list(map(int, m.near[u])), list(map(int, m.priority[u]))] for u in roster
    }
    # Store free single histories only in the blinded follow-up campaigns.
    out = dict(
        level=level,
        path=path,
        buyers=buyers,
        tips=[sides[9][0], sides[21][0]],
        chart=chart,
        cases=cases,
    )
    if holdout:
        out.update(free=free, books=list(library))
    name = "held" if holdout else "books"
    dump(Path(__file__).with_name(f"{name}{level}.json.gz"), out, record)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "guide", type=Path, nargs="?", default=Path(__file__).resolve().parent.parent
    )
    p.add_argument("--record", action="store_true")
    p.add_argument("--holdout", action="store_true")
    opts = p.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for level in (3, 202):
        run(level, opts.guide.resolve(), opts.record, opts.holdout)
