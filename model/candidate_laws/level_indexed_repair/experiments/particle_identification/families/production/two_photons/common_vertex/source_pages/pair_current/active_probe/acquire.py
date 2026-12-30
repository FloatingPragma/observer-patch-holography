"""Redeem a certified output and an independent moving probe in the same native bank."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
common = run_path(str(HERE.parent / "acquire.py"))
guide, S, LAB = (common[k] for k in ("guide", "S", "LAB"))
A, B = guide["A"], guide["B"]
reader = run_path(str(HERE / "read.py"))


def acquire(width, extra=False, blind=False, lead=None):
    ref = guide["load"](common["HERE"].parents[1] / "shared_analyzer/releases.json.gz")
    old = guide["load"](guide["SOURCE"]["PAIR"] / "books.json.gz")
    sites = old["sites"]
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    rail = reader["rail"]
    paths = ref["paths"]
    assert not set(rail[1:]) & set(map(int, ref["chart"]))
    live = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    live[[ids[u] for u in sites[:6]]] = 1
    hand[[ids[u] for u in sites[:6]]] = list(product(range(3), repeat=6))[15]
    for j, t in enumerate(sites[6:12]):
        for u in sites[12 + 2 * j : 14 + 2 * j]:
            hand[ids[u]] = S.chart(u).index(t)
    for path in paths:
        for u, v in zip(path, path[1:]):
            hand[ids[u]] = S.chart(u).index(v)
            if u not in sites[6:12]:
                live[ids[u]] = 1
    hand[ids[A]], hand[ids[B]] = S.chart(A).index(B), S.chart(B).index(A)
    for u, v in zip(rail, [A, *rail[:-1]], strict=True):
        live[ids[u]] = 1
        hand[ids[u]] = S.chart(u).index(v)
    assert S.chart(A) == (rail[0], guide["INLET"], B)

    if lead is not None:
        edge = (32670720, 33358337)
        for h in edge:
            assert hand[ids[h]] == live[ids[h]] == 0
            hand[ids[h]] = S.chart(h).index(edge[1 - h % 2])

    def words(bank):
        return {
            str(names[int(i)]): bank.words(i).tobytes().hex()
            for i in np.flatnonzero(bank.credit + bank.debit)
        }

    def buy(bank, funding):
        grants = [ids[u] for u in funding]
        next_bank = S.reserve(bank, grants)
        S.advance_reserved(next_bank, grants)
        assert next_bank.settled and not next_bank.stock[mesh.sink]
        return next_bank

    out = []
    for priority in (0, 1):
        order = mesh.priority.copy()
        ring_ids = [ids[u] for u in sites[:6]]
        if priority:
            order[ring_ids] = order[ring_ids, ::-1]
        chart = {}
        cases = {}
        program = (
            product(("live", "local", "detour", "local_bend"), (2, 3), (21, 22))
            if blind
            else reader["settings"](extra)
        )
        for role, index, length in program:
            marked = not blind and role != "unmarked"
            actual = role not in ("local", "local_bend")
            mask = np.zeros_like(mesh.mask)
            if marked:
                mask[ids[sites[1]]], mask[ids[sites[4]]] = 1, 2
                mask[[ids[u] for u in sites[6:12]]] = 4
                probe_marks = (length,) if role == "tie" else reader["lengths"]
                mask[[ids[rail[k - 1]] for k in probe_marks]] = 8
            stock = live.copy()
            ready = hand.copy()
            if role in ("detour", "local_bend"):
                detour = reader["detour"]
                assert all(u in ids for u in detour)
                stock[[ids[u] for u in detour[1:-1]]] = 1
                for u, v in zip(detour, detour[1:]):
                    ready[ids[u]] = S.chart(u).index(v)
            if actual:
                stock[ids[sites[1]]] += 1
                stock[ids[sites[4]]] += 1
            before = S.Settlement(
                replace(mesh, priority=order, stock=stock, hand=ready, mask=mask)
            ).advance()
            field = buy(before, [B, B])
            if lead is not None:
                field = buy(field, [edge[lead]] * 2)
            funding = []
            if role == "relay":
                funding.append(paths[3][1])
            elif role != "pilot":
                funding.extend([paths[index][0]] * (1 if actual else 2))
            if length:
                funding.append(rail[length - 1])
            end = buy(field, funding)
            original, driven, final = (words(x) for x in (before, field, end))
            for u in map(int, final):
                chart[str(u)] = [
                    list(S.chart(u)),
                    [names[i] for i in order[ids[u]] if i >= 0],
                ]
            page = int(end.page[ids[A], 0])
            writer = [names[(page & 0xFFFFFFFF) - 1], page >> 32] if page else None
            cases[f"{role}/{index}/{length}"] = {
                "source": original,
                "field": reader["diff"](driven, original),
                "payments": reader["diff"](final, driven),
                "page": writer,
            }
        out.append({"chart": chart, "cases": cases})
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for extra, name in (
        (False, "books"),
        (True, "held"),
        (False, "blind"),
        (False, "even"),
        (False, "odd"),
    ):
        lead = {"even": 0, "odd": 1}.get(name)
        out = acquire(10, extra, blind=name == "blind" or lead is not None, lead=lead)
        assert out == acquire(
            12, extra, blind=name == "blind" or lead is not None, lead=lead
        )
        raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not target.exists():
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
    print("Both native collars reproduced the joint flights.")
