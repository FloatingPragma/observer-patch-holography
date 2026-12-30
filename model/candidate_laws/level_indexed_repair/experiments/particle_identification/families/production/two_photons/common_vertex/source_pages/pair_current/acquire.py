"""Carry the dated pair pages over the previously verified common-analyzer guides."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
guide = run_path(str(HERE.parents[1] / "shared_analyzer/acquire.py"))
S, LAB, A, B = (guide[k] for k in ("S", "LAB", "A", "B"))
reader = run_path(str(HERE / "read.py"))


def acquire(width):
    base = guide["load"](guide["SOURCE"]["PAIR"] / "books.json.gz")
    record = guide["load"](HERE.parents[1] / "shared_analyzer/releases.json.gz")
    event = guide["load"](HERE.parents[1] / "controls.json.gz")["15/1"][0]
    sites = base["sites"]
    paths = [
        [u, *p]
        for u, p in zip(
            sites[6:12], guide["routes"](sites[:6], sites[12::2]), strict=True
        )
    ]
    assert paths == record["paths"]
    watched = list(map(int, record["chart"]))
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    ring, rim = sites[:6], sites[6:12]
    live = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    live[[ids[u] for u in ring]] = 1
    hand[[ids[u] for u in ring]] = list(product(range(3), repeat=6))[15]
    for j, t in enumerate(rim):
        for u in sites[12 + 2 * j : 14 + 2 * j]:
            hand[ids[u]] = S.chart(u).index(t)
    for path in paths:
        for u, v in zip(path, path[1:]):
            hand[ids[u]] = S.chart(u).index(v)
            if u not in rim:
                live[ids[u]] = 1
    hand[ids[A]] = S.chart(A).index(B)
    hand[ids[B]] = S.chart(B).index(A)

    def words(bank):
        out = {
            str(u): bank.words(ids[u]).tobytes().hex()
            for u in watched
            if bank.debit[ids[u]] + bank.credit[ids[u]]
        }
        assert (
            sum(len(w) // 2 for w in out.values())
            == bank.debit.sum() + bank.credit.sum()
        )
        return out

    def marks(bank):
        pages = {}
        for u in watched:
            n = int(bank.page[ids[u], 0])
            if n:
                pages[str(u)] = [names[(n & 0xFFFFFFFF) - 1], n >> 32]
        return pages

    def buy(bank, homes):
        grants = [ids[u] for u in homes]
        cp = S.reserve(bank, grants)
        S.advance_reserved(cp, grants)
        assert cp.settled and not cp.stock[mesh.sink]
        return cp

    database = {}
    for reverse in (0, 1):
        priority = mesh.priority.copy()
        if reverse:
            indices = [ids[u] for u in ring]
            priority[indices] = priority[indices, ::-1]
        rig = replace(mesh, priority=priority)
        for guard, order, index, drive, mode in reader["settings"]():
            mask = np.zeros_like(mesh.mask)
            mask[ids[ring[1]]], mask[ids[ring[4]]] = 1, 2
            high = {
                "source": rim,
                "relay": [path[1] for path in paths],
                "analyzer": [A],
                "none": [],
            }[guard]
            mask[[ids[u] for u in high]] = 4
            stock = live.copy()
            if mode == "free":
                stock[ids[rim[index]]] += 1
            grants = {"joint": (1, 4), "ab": (1,), "ba": (4,), "blank": ()}[order]
            for j in grants:
                stock[ids[ring[j]]] += 1
            bank = S.Settlement(replace(rig, stock=stock, hand=hand.copy(), mask=mask))
            if mode == "free":
                vertex = ids[ring[event["worker"]]]
                target = len(bytes.fromhex(event["prefix"][str(event["worker"])]))
                while len(bank.words(vertex)) < target:
                    assert not bank.settled
                    bank.advance(limit=1)
                assert bank.stock[vertex] == 3
            else:
                bank.advance()
                if order in ("ab", "ba"):
                    bank = buy(bank, [ring[4 if order == "ab" else 1]])
            initial = words(bank)
            initial_pages = marks(bank)
            field = {"in": [B, B], "out": [A, A], "zero": [A, B]}[drive]
            if mode == "free":
                deposits = [ids[u] for u in field]
                armed = S.reserve(bank, deposits)
                S.advance_reserved(armed, deposits, limit=0)
                if drive != "zero":
                    assert (
                        LAB["challenge"].__globals__["mounted"](armed, [deposits[0]])
                        == 0
                    )
                end = S.reserve(armed, [])
                end.advance()
            else:
                armed = buy(bank, field)
                path = paths[index]
                give = {
                    "stopped": [path[0]],
                    "bypass": [path[1]],
                    "local": [path[0], path[0]],
                }[mode]
                end = buy(armed, give)
            assert end.settled
            during = words(armed)
            final = words(end)
            key = f"{reverse}/{guard}/{order}/{index}/{drive}/{mode}"
            database[key] = dict(
                source=initial,
                drive=reader["difference"](during, initial),
                flight=reader["difference"](final, during),
                source_pages=initial_pages,
                pages=marks(end),
                partner=LAB["challenge"](end, ids, rim[5 - index]),
            )
    return {"runs": database}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    records = acquire(8)
    assert records == acquire(10)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(records["runs"]), "continuations reproduce at both collars")
