"""Two mutual reporting clocks on the freely paying held guide, with separate work bids."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
SERVICE = BASE["SERVICE"]
PAY = run_path(str(HERE.parent / "third_report/acquire.py"))["PAY"]
S, B, G, P = 1357, 1358, 1765, 1674
MOUNTS = ((1712, 1719), (1358, 1353))


def opening(width, door, clocks):
    writer, receiver = clocks
    mesh, loc, near = BASE["mounted"](width, "primary", 42, receiver, writer)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    stock[loc[G]] = stock[loc[P]] = 0
    for u, step in ((1714, 2), (1719, 1)):
        hand[loc[u]] = (hand[loc[u]] + step) % 3
    hand[loc[S]] = door
    hand[loc[G]] = near[G].index(P)
    for u, v in zip(BASE["PILOT"], BASE["PILOT"][1:]):
        hand[loc[u]] = near[u].index(v)
    return replace(mesh, stock=stock, hand=hand), loc, near


def purchase(bank, i, jobs):
    """Count paid grants by refusal, saving both versions of each successful ticket."""
    child = SERVICE["reserve"](bank, [i] * (jobs + 1))
    spent = 0
    sales = []
    for _ in range(jobs):
        while (ticket := PAY(child, i)) is None:
            SERVICE["advance_reserved"](child, [i], limit=0)
            spent += 1
        sales.append([spent, *[None if x is None else int(x) for x in ticket]])
    return sales


def sellers(near, loc):
    distance = {S: 0}
    todo = deque([S])
    while todo:
        u = todo.popleft()
        if distance[u] == 6:
            continue
        for v in near[u]:
            if v in loc and v not in distance:
                distance[v] = distance[u] + 1
                todo.append(v)
    return sorted(set(distance) | set(BASE["PILOT"]) | {G, P})


def run(width):
    surveys, shots, ports = {}, {}, {}
    for door in (0, 1):
        for mount in MOUNTS:
            mesh, loc, near = opening(width, door, mount)
            names = {i: u for u, i in loc.items()}
            empty = BASE["Settlement"](mesh)
            menu = {str(u): purchase(empty, loc[u], 3) for u in sellers(near, loc)}
            assert surveys.setdefault(str(door), menu) == menu
            programs = {"blank": (), "A": (S,)}
            if door == 1:
                programs.update(B=(B,), AB=(S, B))
            for arm, sources in programs.items():
                stock = mesh.stock.copy()
                for u in sources:
                    stock[loc[u]] += 1
                bank = BASE["Settlement"](replace(mesh, stock=stock))
                bank.advance()
                assert bank.settled and not bank.stock[mesh.sink]
                books = BASE["words"](bank, loc, near)
                bids = {str(u): purchase(bank, loc[u], 1)[0] for u in (G, P)}
                key = f"{door}/{arm}"
                entry = shots.setdefault(
                    key, {"books": books, "bids": bids, "clocks": {}}
                )
                assert entry["books"] == books and entry["bids"] == bids
                entry["clocks"][str(mount[0])] = [
                    list(bank.journal(loc[u])) for u in mount
                ]
            # Every survey recipient supplies its incoming register order, including
            # workers outside the set of sellers. Missing working addresses read null.
            for name in set(menu) | {
                str(row[2])
                for rows in menu.values()
                for row in rows
                if row[2] is not None
            }:
                i = loc[int(name)]
                chart = [
                    [names.get(int(x)) for x in row]
                    for row in (mesh.near[i], mesh.priority[i])
                ]
                assert ports.setdefault(name, chart) == chart
    return {"ports": ports, "menus": surveys, "shots": shots}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = run(17)
    assert result == run(18)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Both physical collars match on all work bids, clock mounts and science books."
    )
