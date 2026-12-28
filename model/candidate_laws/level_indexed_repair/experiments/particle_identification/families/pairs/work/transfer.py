"""Bring the three measured deposits to one native work receiver on a fixed guide."""

from collections import deque
from dataclasses import replace
from functools import cache
from pathlib import Path
import argparse
import gzip
import json

from inventory import advance_reserved, chart, fly, launch, recent, reserve, setup

HERE = Path(__file__).resolve().parent
PARENT = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
WELLS = tuple(PARENT["query"][i] for i in (76, 119, 49))
MODES = ("0", "2", "4", "pilots", "standard0", "standard2", "standard4")


def tree(start, adjacency, stops=()):
    previous = {start: None}
    frontier = deque([start])
    while frontier:
        u = frontier.popleft()
        if u in stops and u != start:
            continue
        for v in adjacency[u]:
            if v not in previous:
                previous[v] = u
                frontier.append(v)
    return previous


@cache
def guides():
    # Commission inside the smaller collar, outside all parent flights.
    base, _, _, parked, _ = setup(10, 0)
    allowed = {
        2 * h + lane
        for i, h in enumerate(base.names)
        for lane in range(2)
        if base.active[2 * i + lane]
    }
    occupied = parked | {
        int(u)
        for row in PARENT["trials"].values()
        for frame in row["flight"]
        for u in frame
    }
    allowed -= occupied - set(WELLS)
    edges = {u: [v for v in chart(u) if v in allowed] for u in allowed}
    distances = []
    for well in WELLS:
        parents = tree(well, edges, WELLS)
        depth = {well: 0}
        for u, prev in parents.items():
            if prev is not None:
                depth[u] = 1 + depth[prev]
        distances.append(depth)
    options = set.intersection(*(set(d) for d in distances)) - set(WELLS)
    for hub in sorted(
        options,
        key=lambda u: (max(d[u] for d in distances), sum(d[u] for d in distances), u),
    ):
        parents = tree(hub, edges, WELLS)
        routes = []
        for well in WELLS:
            path = [well]
            while path[-1] != hub:
                path.append(parents[path[-1]])
            routes.append(path)
        used = {u for path in routes for u in path}
        for receiver in edges[hub]:
            if receiver in used:
                continue
            for payee in edges[receiver]:
                if payee not in used:
                    return [path + [receiver] for path in routes], receiver, payee
    raise ValueError(
        "No common receiver and independent payee in the commissioned region"
    )


@cache
def prepared(wide, priority):
    base, loc, ring, _, _ = setup(wide, priority)
    paths, receiver, payee = guides()
    stock = base.stock.copy()
    hand = base.hand.copy()
    directions = {u: v for path in paths for u, v in zip(path, path[1:])}
    for path in paths:
        for u, v in zip(path, path[1:]):
            assert directions[u] == v
    for u, v in directions.items():
        assert stock[loc(u)] == 0
        stock[loc(u)] = int(u not in WELLS)
        hand[loc(u)] = chart(u).index(v)
    assert stock[loc(receiver)] == stock[loc(payee)] == 0
    hand[loc(receiver)] = chart(receiver).index(payee)
    return replace(base, stock=stock, hand=hand), loc, ring


def issue(bank, grants, rosters):
    earlier = bank.credit + bank.debit
    child = reserve(bank, grants)
    advance_reserved(child, grants)
    assert child.settled
    return child, recent(child, earlier, rosters)


def acquire(wide):
    paths, receiver, payee = guides()
    result = {}
    rosters = [{}, {}]
    for priority in (0, 1):
        base, loc, ring = prepared(wide, priority)
        roster = rosters[priority]
        for short in (0, 1):
            for pilots in (0, 1):
                for mode in MODES:
                    prefix = "pilots" if mode.startswith("standard") else mode
                    funding = launch(ring, short, pilots, prefix)
                    if mode.startswith("standard"):
                        funding.append(WELLS[int(mode[-1]) // 2])
                    bank, flight = fly(base, loc, funding, roster)
                    parent_key = f"{priority}/{short}/{pilots}/{prefix}"
                    assert flight == PARENT["trials"][parent_key]["flight"]
                    arms = {}
                    for mask in range(8):
                        grants = [
                            loc(u) for i, u in enumerate(WELLS) if mask & (1 << i)
                        ]
                        captured, query = issue(bank, grants, roster)
                        _, task = issue(captured, [loc(receiver)], roster)
                        arms[mask] = {"query": query, "task": task}
                    key = f"{priority}/{short}/{pilots}/{mode}"
                    result[key] = {"flight": flight, "funding": funding, "arms": arms}
    return {
        "paths": paths,
        "receiver": receiver,
        "payee": payee,
        "wells": WELLS,
        "rosters": rosters,
        "trials": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    books = acquire(13)
    assert acquire(15) == books
    raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "transfer-books.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Replayed 56 openings, each with 8 independent query settings, on both collars."
    )
