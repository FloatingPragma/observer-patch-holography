"""Redeem two identified products into the same passive guide."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
G = run_path(str(BASE / "shared_analyzer/acquire.py"))
S = G["S"]
GUIDES = G["load"](BASE / "shared_analyzer/releases.json.gz")
ORIGINAL = G["load"](G["SOURCE"]["PAIR"] / "books.json.gz")
SITES = ORIGINAL["sites"]
PATHS = GUIDES["paths"]
A, B = G["A"], G["B"]
LEFT, RIGHT = 2, 3
KEYS = ("none", "left", "right", "together", "LR", "RL", "LL", "RR")
SLOTS = {
    "none": [],
    "left": ["L"],
    "right": ["R"],
    "together": ["LR"],
    "LR": ["L", "R"],
    "RL": ["R", "L"],
    "LL": ["LL"],
    "RR": ["RR"],
}


def run(
    width,
    opening_number=15,
    axis=1,
    held=False,
    paired_only=False,
    bids=False,
    unlabelled=False,
):
    mesh, ids, _ = G["LAB"]["LAB"]["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    ring, rim = SITES[:6], SITES[6:12]
    live = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    live[[ids[u] for u in ring]] = 1
    mask = np.zeros_like(mesh.mask)
    mask[ids[ring[axis]]], mask[ids[ring[axis + 3]]] = 1, 2
    mask[[ids[u] for u in rim]] = 4
    hand[[ids[u] for u in ring]] = list(product(range(3), repeat=6))[opening_number]
    for j, t in enumerate(rim):
        for u in SITES[12 + 2 * j : 14 + 2 * j]:
            hand[ids[u]] = S.chart(u).index(t)
    for path in PATHS:
        for u, v in zip(path, path[1:]):
            hand[ids[u]] = S.chart(u).index(v)
            if u not in rim:
                live[ids[u]] = 1
    hand[ids[A]], hand[ids[B]] = S.chart(A).index(B), S.chart(B).index(A)

    def pay(bank, grants):
        gates = [ids[u] for u in grants]
        end = S.reserve(bank, gates)
        S.advance_reserved(end, gates)
        assert end.settled and not end.stock[mesh.sink]
        return end

    def read(bank):
        hist = {}
        pages = {}
        for i in np.flatnonzero(bank.credit + bank.debit):
            u = names[i]
            hist[u] = bank.words(i).tobytes().hex()
            p = int(bank.page[i, 0])
            if p:
                pages[u] = [names[(p & 0xFFFFFFFF) - 1], p >> 32]
        return {"words": hist, "pages": pages}

    def purchase(bank, buyers):
        cp = S.reserve(bank, [ids[u] for u in buyers for _ in range(2)])
        lab = G["LAB"]["challenge"].__globals__
        bought = []
        panel = {}
        for u in buyers:
            attempts = []
            for cost in range(3):
                if cost:
                    S.advance_reserved(cp, [ids[u]], limit=0)
                before = lab["counts"](cp)
                status = lab["mounted"](cp, [ids[u]])
                changed = lab["delta"](cp, before)
                attempts.append([status, changed])
                for home in changed:
                    h = int(home)
                    panel[h] = [
                        list(S.chart(h)),
                        [names[j] for j in cp.priority[ids[h]] if j >= 0],
                    ]
                if status == 0:
                    break
                assert status == 8 and cost < 2
            bought.append(attempts)
        return {"buyers": buyers, "attempts": bought, "chart": panel}

    book = {}
    for priority in (0, 1):
        chart = {}
        cases = {}
        order = mesh.priority.copy()
        if priority:
            order[[ids[u] for u in ring]] = order[[ids[u] for u in ring], ::-1]
        for mode in (
            ("recorded", "staggered_L", "staggered_R")
            if held
            else ("recorded", "fresh", "unmarked", "primed")
        ):
            stock = live.copy()
            marks = (
                np.zeros_like(mask) if unlabelled or mode == "unmarked" else mask.copy()
            )
            if mode != "fresh":
                if mode != "staggered_R":
                    stock[ids[ring[axis]]] += 1
                if mode != "staggered_L":
                    stock[ids[ring[axis + 3]]] += 1
            if mode == "primed":
                # Challenge both products without a later grant at either catcher.
                for j in (LEFT, RIGHT):
                    stock[ids[rim[j]]] += 1
            opening = S.Settlement(
                replace(mesh, priority=order, stock=stock, hand=hand.copy(), mask=marks)
            )
            if mode == "primed":
                while not opening.settled and opening.stock[ids[ring[3]]] != 3:
                    opening.advance(limit=1)
                assert opening.stock[ids[ring[3]]] == 3
                deposits = [ids[B], ids[B]]
                field = S.reserve(opening, deposits)
                S.advance_reserved(field, deposits, limit=0)
                assert (
                    G["LAB"]["challenge"].__globals__["mounted"](field, [ids[B]]) == 0
                )
            else:
                opening.advance()
                if mode.startswith("staggered"):
                    opening = pay(
                        opening, [ring[axis + (3 if mode == "staggered_L" else 0)]]
                    )
                field = pay(opening, [B, B])
            for which in (
                ("together",)
                if mode == "primed"
                else ("together",)
                if paired_only
                else KEYS
            ):
                end = field
                if mode == "primed":
                    end = S.reserve(field, [])
                    end.advance()
                    assert end.settled
                else:
                    funded = set()
                    for batch in SLOTS[which]:
                        gates = []
                        for side in batch:
                            h = rim[LEFT if side == "L" else RIGHT]
                            gates.append(h)
                            if mode == "fresh" and side not in funded:
                                # Empty catcher costs one additional grant at first issue.
                                gates.append(h)
                            funded.add(side)
                        end = pay(end, gates)
                case = {
                    "source": read(opening),
                    "driven": read(field),
                    "final": read(end),
                }
                if bids:
                    cases[f"{mode}/{which}"] = [
                        purchase(end, pair)
                        for pair in ([33360908, 33358352], [33358352, 33360908])
                    ]
                    continue
                for u in case["final"]["words"]:
                    chart[u] = [
                        list(S.chart(u)),
                        [names[i] for i in order[ids[u]] if i >= 0],
                    ]
                cases[f"{mode}/{which}"] = case
        book[str(priority)] = {"chart": chart, "cases": cases}
    return book


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or set(args) - {"--record", "--held", "--all", "--bids"}:
        raise SystemExit("Enable assertions. --record creates the archive.")
    if "--bids" in args:
        samples = run(8, bids=True)
        assert samples == run(10, bids=True)
        path = HERE / "bids.json.gz"
    elif "--all" in args:
        source = G["load"](BASE / "source_pages/books.json.gz")
        pairs = {}
        all_eligible = []
        for key, rows in source.items():
            shops = tuple(
                sorted(int(i) - 6 for i in rows["4/joint"] if 6 <= int(i) < 12)
            )
            assert len(shops) == 2
            pairs.setdefault(shops, key)
            if shops == (LEFT, RIGHT):
                all_eligible.append(key)
        assert len(pairs) == 15 and len(all_eligible) == 102
        keys = sorted(set(all_eligible) | set(pairs.values()))

        def sweep(width):
            result = {}
            for key in keys:
                sample = run(
                    width, *map(int, key.split("/")), held=True, paired_only=True
                )
                # Keep the matching words at all stations, both final pages and source cuts.
                result[key] = sample
            return result

        samples = sweep(8)
        assert samples == sweep(10)
        path = HERE / "other_openings.json.gz"
    elif "--held" in args:
        keys = [key for key, case in GUIDES["cases"].items() if case["ends"] == [2, 3]]
        assert len(keys) == 20 and "15/1" in keys

        def sweep(width):
            return {
                key: run(width, *map(int, key.split("/")), held=True) for key in keys
            }

        samples = sweep(8)
        assert samples == sweep(10)
        path = HERE / "held.json.gz"
    else:
        samples = run(8)
        assert samples == run(10)
        path = HERE / "books.json.gz"
    archive = json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in args:
        with path.open("xb") as fh:
            fh.write(gzip.compress(archive, mtime=0))
    assert gzip.decompress(path.read_bytes()) == archive
    print("Both physical collars returned identical records.")
