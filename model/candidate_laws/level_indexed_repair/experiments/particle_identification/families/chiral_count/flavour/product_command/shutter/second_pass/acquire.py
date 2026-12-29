"""Interchange ordinary courier receipts after priming all page slots at one catcher."""

from dataclasses import replace
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SHUTTER = run_path(str(HERE.parent / "acquire.py"))
S, LAB, NATIVE = (SHUTTER[k] for k in ("S", "LAB", "NATIVE"))
TARGET = 33363974


def acquire(radius):
    mesh, ids, _ = LAB["MOUNT"]["apparatus"](radius)
    names = {i: u for u, i in ids.items()}
    donors, sources, routes = SHUTTER["layout"](TARGET)
    active = {TARGET, *donors, *(v for path in routes for v in path)}
    active.update(v for helper, author, _, _ in sources for v in (helper, author))
    cases = []
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        hands, stock, marks = (
            np.zeros_like(v) for v in (mesh.hand, mesh.stock, mesh.mask)
        )
        stock[[ids[u] for u in active - {TARGET}]] = 1
        for u in donors:
            hands[ids[u]] = S.chart(u).index(TARGET)
        for helper, author, courier, slot in sources:
            bit = slot & -slot
            marks[ids[author]], marks[ids[helper]] = bit, slot - bit
            hands[ids[helper]] = S.chart(helper).index(author)
            hands[ids[author]] = S.chart(author).index(courier)
        cold = S.Settlement(
            replace(mesh, hand=hands, stock=stock, mask=marks, priority=priority)
        ).advance()
        assert not len(cold.tape)
        bank = S.reserve(cold, {ids[u]: 30 for u in active})

        def pay(b, u, dest, fund=True):
            assert S.chart(u)[int(b.hand[ids[u]])] == dest
            if fund:
                S.advance_reserved(b, [ids[u]], limit=0)
            assert NATIVE["mounted"](b, [ids[u]]) == 0

        def panel(b):
            words = NATIVE["delta"](b, np.zeros_like(b.credit))
            pages = {}
            for name in words:
                slots = {
                    str(SHUTTER["PAIRS"][k]): [
                        names[(int(n) & 0xFFFFFFFF) - 1],
                        int(n) >> 32,
                    ]
                    for k, n in enumerate(b.page[ids[int(name)]])
                    if n
                }
                if slots:
                    pages[name] = slots
            assert not any(
                getattr(b, k).any()
                for k in ("known", "offer", "ack", "front", "direct", "first")
            )
            funding = {
                f"{names[u]}/{j}": list(ns) for (u, j), ns in b.funding_log.items()
            }
            return dict(
                words=words,
                pages=pages,
                funding=funding,
                collected=int(b.stock[mesh.sink]),
            )

        payer = donors[2]
        pay(bank, payer, TARGET)
        for _ in range(2):
            pay(bank, payer, S.chart(payer)[int(bank.hand[ids[payer]])])
        for helper, author, courier, _ in sources:
            pay(bank, helper, author)
            pay(bank, author, courier)
        start = panel(bank)
        for u in donors:
            pay(bank, u, TARGET)
        first = panel(bank)
        for u in donors:
            pay(bank, TARGET, u, fund=False)
        for u in donors:
            while (dest := S.chart(u)[int(bank.hand[ids[u]])]) != TARGET:
                pay(bank, u, dest)
        ready = panel(bank)
        assert bank.stock[ids[TARGET]] == 1
        trials = {}
        for order in permutations(range(3)):
            b = S.reserve(bank, [])
            for i in order:
                pay(b, donors[i], TARGET)
            second = panel(b)
            for u in donors:
                pay(b, TARGET, u, fund=False)
            replies = panel(b)
            S.advance_reserved(b, [])
            assert max(b.stock[: mesh.sink]) <= 1
            trials["".join(map(str, order))] = [second, replies, panel(b)]

        visited = set(trials["012"][-1]["words"])
        doors = {
            u: [names.get(int(v), -1) for v in mesh.near[ids[int(u)]]] for u in visited
        }
        incoming = {
            u: [names.get(int(v), -1) for v in priority[ids[int(u)]]] for u in visited
        }
        cases.append(
            dict(
                target=TARGET,
                donors=donors,
                doors=doors,
                priority=incoming,
                start=start,
                first=first,
                ready=ready,
                trials=trials,
            )
        )
    return cases


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    cases = acquire(8)
    assert cases == acquire(10)
    raw = json.dumps(cases, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Both mounted collars reproduced every second-pass fork and free continuation."
    )
