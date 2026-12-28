"""Release up to two units and stop on their common receiver's last credit."""

from collections import deque
from dataclasses import replace
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "recoil"))
from common import LEADS, fixture, whole

LONG_TWO = (
    1898,
    1915,
    1918,
    1917,
    1906,
    1911,
    1908,
    1867,
    1882,
    1887,
    1884,
    1861,
    1954,
    1959,
    1952,
    1857,
    1862,
    1859,
    1880,
    1869,
    1870,
    1865,
    1904,
    1809,
    1814,
    1813,
    1818,
    1803,
    1892,
    1895,
    1888,
    1841,
)


def shortest(start, end, forbidden):
    queue = deque([start])
    previous = {start: None}
    while queue:
        node = queue.popleft()
        if node == end:
            path = [node]
            while previous[node] is not None:
                node = previous[node]
                path.append(node)
            return tuple(reversed(path))
        for other in whole.chart(node):
            if (
                other not in previous
                and other not in forbidden
                and not whole.drain(other // 2)
            ):
                previous[other] = node
                queue.append(other)
    raise ValueError("Third lead is unreachable")


def run(long_two):
    guide, support, ready = fixture(2000)
    ports = guide["ports"]
    middle = len(LEADS) // 2
    receiver = LEADS[middle]
    paths = {0: LEADS[: middle + 1], 2: tuple(reversed(LEADS[middle:]))}
    (side,) = set(whole.chart(receiver)) - {s[-2] for s in paths.values()}
    start = ports[4]["trap"]
    third = shortest(start, side, (support | set(LEADS)) - {start})
    paths[4] = (*third, receiver)
    if long_two:
        paths[2] = LONG_TWO
    path_stations = set()
    for path in paths.values():
        assert len(path) == len(set(path)) and all(
            not whole.drain(u // 2) for u in path
        )
        assert path_stations.isdisjoint(path[:-1])
        path_stations.update(path[:-1])
        for u, v in zip(path, path[1:]):
            ready[u] = whole.chart(u).index(v)
    support.update(path_stations | {receiver})
    mesh = whole.native_map(support)
    local = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in support}
    physical = {i: u for u, i in local.items()}
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for u, side in ready.items():
        hand[local[u]] = side
    where = local[receiver]
    stock[where] = 0
    initial = whole.Settlement(replace(mesh, stock=stock, hand=hand)).advance()

    def spend(bank, deposit):
        grants = [where] * deposit
        test = whole.reserve(bank, grants)
        whole.advance_reserved(test, grants, limit=0)
        before = test.credit + test.debit
        debit = int(test.debit[where])
        while test.debit[where] == debit and not test.settled:
            whole.advance_reserved(test, limit=1)
        pages = {}
        for i in np.flatnonzero(test.credit + test.debit > before):
            u = physical[int(i)]
            pages[str(u)] = dict(
                earlierCredit=int(bank.credit[i]),
                earlierDebit=int(bank.debit[i]),
                words=test.words(i)[int(before[i]) :].tobytes().hex(),
            )
        assert test.stock[mesh.sink] == 0
        return dict(deposit=deposit, clearance=bool(test.settled), pages=pages)

    def acquire(grants):
        donors = [d for batch in grants for d in batch]
        bank = whole.reserve(initial, [local[u] for u in donors])
        released = 0
        for batch in grants:
            assert all(bank.credit[local[u]] + bank.debit[local[u]] == 0 for u in batch)
            released += len(batch)
            whole.advance_reserved(bank, [local[u] for u in batch], limit=0)
            visits = 0
            while bank.credit[where] < released:
                assert not bank.settled and visits < 128
                whole.advance_reserved(bank, limit=1)
                visits += 1
            assert bank.credit[where] == released and bank.debit[where] == 0
        pages = {
            str(physical[int(i)]): bank.words(i).tobytes().hex()
            for i in np.flatnonzero(bank.credit + bank.debit)
        }
        assert bank.stock[mesh.sink] == 0 and int(bank.stock[where]) == len(donors)
        difference = bank.stock - initial.stock
        difference[where] -= len(donors)
        assert not np.any(difference)
        return dict(funding=grants, pages=pages, work=[spend(bank, b) for b in (0, 1)])

    cases = {"sham": acquire([])}
    for i, port in ports.items():
        for k, d in enumerate(port["donors"]):
            cases[f"solo/{i}/{k}"] = acquire([[d]])
    for i, j in combinations(ports, 2):
        for a, b in product((0, 1), repeat=2):
            x, y = ports[i]["donors"][a], ports[j]["donors"][b]
            key = f"{i},{j}/{a}{b}"
            for name, grants in (
                ("joint", [[x, y]]),
                ("ij", [[x], [y]]),
                ("ji", [[y], [x]]),
            ):
                cases[f"{key}/{name}"] = acquire(grants)
    direct = [spend(initial, n) for n in range(4)]
    visited = {int(h) for row in cases.values() for h in row["pages"]}
    visited.update(
        int(h) for row in cases.values() for w in row["work"] for h in w["pages"]
    )
    visited.update(int(h) for w in direct for h in w["pages"])
    contacts = {}
    for u in sorted(visited):
        i = local[u]
        neighbours = whole.chart(u)
        for side, v in enumerate(neighbours):
            j = int(mesh.near[i, side])
            if whole.drain(v // 2):
                assert j == mesh.sink
            else:
                assert j != mesh.sink and 2 * mesh.names[j // 2] + j % 2 == v
        priority = [2 * mesh.names[j // 2] + j % 2 for j in mesh.priority[i] if j >= 0]
        assert priority == list(whole.priorities(u))
        contacts[str(u)] = (list(map(int, neighbours)), list(map(int, priority)))
    raw = dict(receiver=receiver, leads=paths, ports=ports, cases=cases, direct=direct)
    return raw, contacts


if __name__ == "__main__":
    groups, aperture = {}, {}
    for name, long in (("short", False), ("long", True)):
        groups[name], local_chart = run(long)
        for u, physical in local_chart.items():
            assert u not in aperture or aperture[u] == physical
            aperture[u] = physical
    out = json.dumps(groups, separators=(",", ":")).encode()
    filename = HERE / "books.json.gz"
    roster = HERE / "aperture.json"
    calibration = json.dumps(aperture, sort_keys=True, separators=(",", ":"))
    if sys.argv[1:] == ["--write"]:
        filename.write_bytes(gzip.compress(out, mtime=0))
        roster.write_text(calibration + "\n")
    elif sys.argv[1:] == ["--aperture"]:
        assert json.loads(out) == json.loads(gzip.decompress(filename.read_bytes()))
        roster.write_text(calibration + "\n")
    else:
        assert json.loads(out) == json.loads(gzip.decompress(filename.read_bytes()))
        assert json.loads(calibration) == json.loads(roster.read_text())
    print(
        "86 whole-Level-202 acquisitions, including the two empty controls, replayed."
    )
