"""Compare a free target's arrival with an independent paid reference at its own detector."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from acquire import HERE, fixture, whole


def pilot_path(trap, blocking):
    sides = [
        v for v in whole.chart(trap) if v not in blocking and not whole.drain(v // 2)
    ]
    assert len(sides) == 2
    entrance, catcher = sorted(sides)
    blocked = blocking | {catcher, trap}
    todo = deque([(trap, entrance)])
    seen = {entrance}
    while todo:
        path = todo.popleft()
        if len(path) == 10:
            return tuple(reversed(path)), catcher
        for n in sorted(whole.chart(path[-1])):
            if n not in blocked | seen and not whole.drain(n // 2):
                seen.add(n)
                todo.append((*path, n))
    raise ValueError("No nine-contact reference guide.")


def run():
    base = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    guide, support, hands = fixture(2000)
    ports = guide["ports"]
    protected = set(guide["ring"])
    for port in ports.values():
        protected.update([port["gate"], port["join"], port["trap"], *port["donors"]])
    output = {}
    for detector, invader in ((2, 2), (0, 4)):
        trap = ports[detector]["trap"]
        path, catcher = pilot_path(trap, protected)
        occupied = support | set(path) | {catcher}
        mesh = whole.native_map(occupied)
        local = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in occupied}
        physical = {v: k for k, v in local.items()}
        hand = mesh.hand.copy()
        stock = mesh.stock.copy()
        for u, k in hands.items():
            hand[local[u]] = k
        for u, v in zip(path, path[1:]):
            hand[local[u]] = whole.chart(u).index(v)
        hand[local[trap]] = whole.chart(trap).index(catcher)
        for k in [p["trap"] for p in ports.values()] + [catcher]:
            stock[local[k]] = 0
        result = {}
        cases = {
            "solo": [ports[detector]["donors"][0]],
            "joint": [ports[0]["donors"][0], ports[invader]["donors"][0]],
            "blank": [],
        }
        for case, donors in cases.items():
            original = (
                base["arms"][f"solo/A/{detector}/0"]
                if case == "solo"
                else base["arms"][f"same/0,{invader}/00"]
                if case == "joint"
                else base["arms"]["sham"]
            )
            for on in (False, True):
                start = stock.copy()
                for u in [*donors, *([path[0]] if on else [])]:
                    start[local[u]] += 1
                bank = whole.Settlement(replace(mesh, hand=hand, stock=start)).advance()
                assert bank.settled and bank.stock[mesh.sink] == 0
                pages = {
                    str(physical[int(j)]): bank.words(int(j)).tobytes().hex()
                    for j in np.flatnonzero(bank.credit + bank.debit)
                }
                for h, page in original["pages"].items():
                    if int(h) != trap:
                        assert pages[h] == page
                if not on:
                    assert pages == original["pages"]
                intake = []
                for w in bytes.fromhex(pages.get(str(trap), "")):
                    assert w < 6
                    if w >= 3:
                        intake.append(whole.priorities(trap)[w - 3])
                flight = ports[detector]["gate"]
                pilot = path[-2]
                expect = (
                    [flight, pilot]
                    if case == "joint"
                    else [pilot, flight]
                    if case == "solo"
                    else [pilot]
                )
                if not on:
                    expect = [u for u in expect if u != pilot]
                assert intake == expect
                assert bank.stock[local[catcher]] == int(on and bool(donors))
                if on:
                    for u, v in zip(path, path[1:]):
                        assert bank.sent[local[u], whole.chart(u).index(v)] == 1
                result[f"{case}/{int(on)}"] = dict(
                    receiverPayers=intake,
                    ownReceiptCredits=list(range(1, len(intake) + 1)),
                    pages=pages,
                )
        output[str(trap)] = dict(pilotPath=path, catcher=catcher, arms=result)
    return output


if __name__ == "__main__":
    result = run()
    p = HERE / "clock-books.json.gz"
    raw = json.dumps(result, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--write"]:
        p.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert json.loads(gzip.decompress(p.read_bytes())) == json.loads(raw)
    for h, case in result.items():
        print(
            h,
            case["arms"]["solo/1"]["receiverPayers"],
            case["arms"]["joint/1"]["receiverPayers"],
        )
