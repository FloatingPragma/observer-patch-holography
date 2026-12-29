"""Move selected paid exterior messages before the retained catcher's three replies."""

from dataclasses import replace
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SHUTTER = (HERE.parents[3] / "experiments/particle_identification/families"
           / "chiral_count/flavour/product_command/shutter")
OLD = run_path(str(SHUTTER / "acquire.py"))
S, LAB, NATIVE = (OLD[k] for k in ("S", "LAB", "NATIVE"))
TARGET = 33363974


def campaign(width):
    mesh, ids, _ = LAB["MOUNT"]["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    neighbours, sources, routes = OLD["layout"](TARGET)
    active = {TARGET, *neighbours, *(u for path in routes for u in path)}
    active.update(u for h, a, _, _ in sources for u in (h, a))
    previous = [c for c in json.loads(gzip.decompress((SHUTTER / "books.json.gz").read_bytes()))
                if c["target"] == TARGET]
    archive = []
    for reverse, original in enumerate(previous):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        hands, stocks, marks = (np.zeros_like(x) for x in (mesh.hand, mesh.stock, mesh.mask))
        stocks[[ids[u] for u in active - {TARGET}]] = 1
        for u in neighbours:
            hands[ids[u]] = S.chart(u).index(TARGET)
        for helper, author, donor, pair in sources:
            bit = pair & -pair
            marks[ids[author]], marks[ids[helper]] = bit, pair - bit
            hands[ids[helper]] = S.chart(helper).index(author)
            hands[ids[author]] = S.chart(author).index(donor)
        cold = S.Settlement(replace(mesh, hand=hands, stock=stocks, mask=marks,
                                    priority=priority)).advance()
        assert not len(cold.tape)
        parent = S.reserve(cold, {ids[u]: 30 for u in active})

        def pay(bank, u, v, fund=True):
            assert S.chart(u)[int(bank.hand[ids[u]])] == v
            if fund:
                S.advance_reserved(bank, [ids[u]], limit=0)
            assert NATIVE["mounted"](bank, [ids[u]]) == 0

        def route(bank, path):
            for u, v in zip(path, path[1:]):
                while (dest := S.chart(u)[int(bank.hand[ids[u]])]) != v:
                    pay(bank, u, dest)
                pay(bank, u, v)

        def snapshot(bank):
            words = NATIVE["delta"](bank, np.zeros_like(bank.credit))
            pages = {
                key: {str(OLD["PAIRS"][k]): [names[(int(v) & 0xffffffff)-1], int(v) >> 32]
                      for k, v in enumerate(bank.page[ids[int(key)]]) if v}
                for key in words
            }
            assert not any(getattr(bank, field).any()
                           for field in ("known", "offer", "ack", "front", "direct", "first"))
            return dict(words=words, pages={k: v for k, v in pages.items() if v},
                        funding={f"{names[u]}/{j}": list(ns)
                                 for (u, j), ns in bank.funding_log.items()},
                        collected=int(bank.stock[mesh.sink]))

        payer = neighbours[2]
        pay(parent, payer, TARGET)
        for _ in range(2):
            pay(parent, payer, S.chart(payer)[int(parent.hand[ids[payer]])])
        for h, a, u, _ in sources:
            pay(parent, h, a)
            pay(parent, a, u)
        assert snapshot(parent) == original["start"]
        trials = {}
        for order in permutations(range(3)):
            word = "".join(map(str, order))
            caught = S.reserve(parent, [])
            for j in order:
                pay(caught, neighbours[j], TARGET)
            assert snapshot(caught) == original["trials"][word]["prefix"]
            for mask in range(8):
                bank = S.reserve(caught, [])
                for j, path in enumerate(routes):
                    if mask & (1 << j):
                        route(bank, path)
                for neighbour in neighbours:
                    pay(bank, TARGET, neighbour, fund=False)
                immediate = snapshot(bank)
                for j, path in enumerate(routes):
                    if not mask & (1 << j):
                        route(bank, path)
                for u in neighbours:
                    route(bank, (u, TARGET))
                for u in neighbours:
                    pay(bank, TARGET, u, fund=False)
                S.advance_reserved(bank, [])
                assert max(bank.stock[:mesh.sink]) <= 1
                final = snapshot(bank)
                if mask in (0, 7):
                    arm = "reply" if mask == 0 else "shutter"
                    panels = original["trials"][word]["choices"][arm]
                    assert immediate == panels[0 if mask == 0 else 1] and final == panels[-1]
                trials[f"{word}/{mask}"] = [immediate, final]
        archive.append(trials)
    return archive


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    trials = campaign(8)
    assert trials == campaign(10)
    payload = json.dumps(trials, sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "books.json.gz"
    if sys.argv[1:] and not output.exists():
        output.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(output.read_bytes()) == payload
    print("Both collars reproduced all 96 selective shutter trials, including both published endpoints.")
