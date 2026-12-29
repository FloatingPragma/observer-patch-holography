"""Hold the first reply until a paid exterior exchange has occupied each missing page."""

from collections import deque
from dataclasses import replace
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
S, LAB, NATIVE = (BASE[k] for k in ("S", "LAB", "NATIVE"))
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
MENU = ((3, 5), (3, 6), (5, 6))


def outside_path(a, b, forbidden):
    queue = deque([(a,)])
    visited = {a, *forbidden}
    while queue:
        path = queue.popleft()
        if path[-1] == b:
            return path
        for v in sorted(S.chart(path[-1])):
            if v not in visited:
                visited.add(v)
                queue.append((*path, v))
    raise ValueError("no exterior route")


def layout(target):
    donors = S.chart(target)
    authors = [sorted(set(S.chart(u)) - {target}) for u in donors]
    used = {target, *donors, *(v for row in authors for v in row)}
    sources = []
    for i, row in enumerate(authors):
        for j, author in enumerate(row):
            helper = next(v for v in S.chart(author) if v not in used)
            used.add(helper)
            sources.append((helper, author, donors[i], MENU[i][j]))
    links = [
        outside_path(donors[i], donors[(i + 1) % 3], {target, donors[(i + 2) % 3]})
        for i in range(3)
    ]
    return donors, sources, links


def acquire(width):
    mesh, ids, _ = LAB["MOUNT"]["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    cases = []
    for target in BASE["RIM"]:
        if target == 33358343:
            continue  # One of the six page authors is a collector register here.
        donors, sources, routes = layout(target)
        payer = donors[2]
        active = {target, *donors, *(v for path in routes for v in path)}
        active.update(v for h, a, _, _ in sources for v in (h, a))
        roster = {
            str(u): [names.get(int(v), -1) for v in mesh.near[ids[u]]]
            for u in active | {v for u in active for v in S.chart(u)}
        }
        for reverse in (False, True):
            priority = mesh.priority
            if reverse:
                priority = np.sort(mesh.near, axis=1)
                priority[priority == mesh.sink] = -1
            hands, stock, marks = (
                np.zeros_like(v) for v in (mesh.hand, mesh.stock, mesh.mask)
            )
            stock[[ids[u] for u in active - {target}]] = 1
            for u in donors:
                hands[ids[u]] = S.chart(u).index(target)
            for helper, author, u, pair in sources:
                bit = pair & -pair
                marks[ids[author]], marks[ids[helper]] = bit, pair - bit
                hands[ids[helper]] = S.chart(helper).index(author)
                hands[ids[author]] = S.chart(author).index(u)
            cold = S.Settlement(
                replace(mesh, hand=hands, stock=stock, mask=marks, priority=priority)
            ).advance()
            assert not len(cold.tape)
            parent = S.reserve(cold, {ids[u]: 30 for u in active})

            def pay(bank, u, dest, fund=True):
                side = int(bank.hand[ids[u]])
                assert S.chart(u)[side] == dest
                if fund:
                    S.advance_reserved(bank, [ids[u]], limit=0)
                assert NATIVE["mounted"](bank, [ids[u]]) == 0

            def steer(bank, u, v):
                while (dest := S.chart(u)[int(bank.hand[ids[u]])]) != v:
                    pay(bank, u, dest)
                pay(bank, u, v)

            def snapshot(bank):
                words = NATIVE["delta"](bank, np.zeros_like(bank.credit))
                pages = {
                    str(u): {
                        str(PAIRS[k]): [names[(int(n) & 0xFFFFFFFF) - 1], int(n) >> 32]
                        for k, n in enumerate(bank.page[ids[u]])
                        if n
                    }
                    for u in map(int, words)
                }
                for key in words:
                    u = ids[int(key)]
                    roster[key] = [names.get(int(v), -1) for v in mesh.near[u]]
                    registered[key] = [names.get(int(v), -1) for v in priority[u]]
                # The ordinary clock-frontier and bilateral peer registers are quiescent.
                assert not any(
                    getattr(bank, key).any()
                    for key in ("known", "offer", "ack", "front", "direct", "first")
                )
                funding = {
                    f"{names[u]}/{j}": list(ns)
                    for (u, j), ns in bank.funding_log.items()
                }
                return {
                    "words": words,
                    "pages": {u: r for u, r in pages.items() if r},
                    "funding": funding,
                    "collected": int(bank.stock[mesh.sink]),
                }

            pay(parent, payer, target)
            # Complete the other two jobs by the science payer while it is unmarked.
            for _ in range(2):
                pay(parent, payer, S.chart(payer)[int(parent.hand[ids[payer]])])
            for h, a, u, _ in sources:
                pay(parent, h, a)
                pay(parent, a, u)
            registered = {
                u: [names.get(int(v), -1) for v in priority[ids[int(u)]]]
                for u in roster
            }
            start = snapshot(parent)
            assert int(parent.mask[ids[target]]) == 0
            assert all(int(parent.mask[ids[u]]) == 7 for u in donors)
            casespec = dict(
                target=target,
                donors=donors,
                sources=sources,
                routes=routes,
                priority=registered,
                doors=roster,
                start=start,
                trials={},
            )
            for order in permutations(range(3)):
                bank = S.reserve(parent, [])
                for i in order:
                    pay(bank, donors[i], target)
                prefix = snapshot(bank)
                decisions = {}
                for first in ("reply", "shutter"):
                    copy = S.reserve(bank, [])
                    panels = []
                    for stage in (first, "shutter" if first == "reply" else "reply"):
                        if stage == "shutter":
                            for path in routes:
                                for u, v in zip(path, path[1:]):
                                    steer(copy, u, v)
                            assert all(
                                set(snapshot(copy)["pages"][str(u)]) == {"3", "5", "6"}
                                for u in donors
                            )
                        else:
                            for u in donors:
                                pay(copy, target, u, fund=False)
                        panels.append(snapshot(copy))
                    # Reopen the exterior with a further full return cycle.
                    for u in donors:
                        steer(copy, u, target)
                    for u in donors:
                        pay(copy, target, u, fund=False)
                    panels.append(snapshot(copy))
                    S.advance_reserved(copy, [])
                    assert max(copy.stock[: mesh.sink]) <= 1
                    panels.append(snapshot(copy))
                    decisions[first] = panels
                casespec["trials"]["".join(map(str, order))] = dict(
                    prefix=prefix, choices=decisions
                )
            cases.append(casespec)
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
    print("Both Level 202 collars reproduced every late-shutter and early-reply book.")
