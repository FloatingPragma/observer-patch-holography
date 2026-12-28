"""Acquire full-sphere ordinary single-surplus tracks and their common detector tasks."""

import argparse
from dataclasses import replace
import gzip
from itertools import pairwise
import json
from pathlib import Path
from random import Random
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402
from ports import GATEWAYS, LEAN  # noqa: E402
from screen import _icosahedron_points  # noqa: E402

SETTINGS = {
    "reference": (1, 0),
    "p-low": (1835, 3),
    "p-high": (1834, 6),
    "n-low": (1836, 7),
    "n-high": (1838, 2),
}
SEED = 6275


def backbone(a, seed):
    eligible = set(map(int, np.flatnonzero(a.active & (a.near != a.sink).all(axis=1))))
    random = Random(seed)
    edges = {}
    for u in sorted(eligible):
        row = [int(v) for v in a.near[u] if int(v) in eligible]
        random.shuffle(row)
        edges[u] = row
    start = min(eligible)
    seen = {start}
    path = [start]
    stack = [iter(edges[start])]
    while stack:
        v = next(stack[-1], None)
        if v is None:
            stack.pop()
            path.pop()
        elif v not in seen:
            path.append(v)
            if len(path) == 1841:
                return path
            seen.add(v)
            stack.append(iter(edges[v]))
    return None


def itinerary(a, spine, length, returns):
    edges = length + 1 - 2 * returns
    stem = spine[-(edges + 2) : -1]
    assert len(stem) == edges + 1
    blocked = set(spine)
    route = []
    for index, (u, v) in enumerate(pairwise(stem)):
        route.append(u)
        sides = list(a.near[u])
        b = int(sides[(sides.index(v) - 1) % 3])
        if (
            index >= 2
            and returns
            and b not in blocked
            and b != a.sink
            and (a.near[b] != a.sink).all()
        ):
            route.extend((b, u))
            blocked.add(b)
            returns -= 1
    route.append(stem[-1])
    assert returns == 0 and len(route) == length + 2
    return route


def funded(bank, grants, roster):
    old = bank.credit + bank.debit
    child = reserve(bank, grants)
    advance_reserved(child, grants)
    assert child.settled and child.stock[child.a.sink] == 0
    rows = {}
    for u in map(int, np.flatnonzero((child.credit + child.debit) != old)):
        rows[str(u)] = child.words(u)[old[u] :].tobytes().hex()
        doors = child.near[u].tolist()
        intake = child.priority[u].tolist()
        assert child.a.sink not in doors and -1 not in intake
        roster[str(u)] = (doors, intake)
    return child, rows


def exposure(a, route, witness, mode, roster):
    stock, hand = a.stock.copy(), a.hand.copy()
    end = route[-1]
    stock[end] = stock[witness] = 0
    for u, v in reversed(list(pairwise(route + [witness]))):
        hand[u] = list(a.near[u]).index(v)
    # Reverse traversal assigns the first required side last at a repeated centre.
    stop = route[len(route) // 2]
    assert route.count(stop) == 1 or mode != "interrupted"
    if mode == "interrupted":
        stock[stop] = 0
    cold = Settlement(replace(a, stock=stock, hand=hand)).advance()
    assert cold.settled and not (cold.credit + cold.debit).any()
    grant = {} if mode == "dark" else {end: 1} if mode == "direct" else {route[0]: 1}
    bank, flight = funded(cold, grant, roster)

    def tasks(bank):
        return {str(n): funded(bank, {end: n} if n else {}, roster)[1] for n in (0, 1)}

    result = dict(flight=flight, tasks=tasks(bank), openingResidents=int(stock.sum()))
    if mode == "interrupted":
        repaired, resumption = funded(bank, {stop: 1}, roster)
        result.update(stop=stop, resumption=resumption, resumedTasks=tasks(repaired))
    return result


def collect():
    a = prepare(4, seed=SEED, placement=1, stock=1)
    spine = backbone(a, SEED)
    assert spine is not None
    vertices = _icosahedron_points()
    directions = np.array([vertices[LEAN[g]] for g in GATEWAYS])
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    gram = directions @ directions.T
    assert np.allclose(
        gram, np.eye(3) + (1 - np.eye(3)) / np.sqrt(5), atol=1e-12, rtol=0
    )
    output = dict(
        level=4,
        seed=SEED,
        working=int(a.active.sum()),
        spine=spine,
        gateways=list(GATEWAYS),
        modes={},
        intakes={},
    )
    for reverse in (False, True):
        if reverse:
            a = prepare(4, seed=SEED, placement=1, stock=1, reverse_priority=True)
        order = "reversed" if reverse else "standard"
        rows, roster = {}, {}
        for label, (length, returns) in SETTINGS.items():
            track = itinerary(a, spine, length, returns)
            rows[label] = exposure(a, track, spine[-1], "science", roster)
            if label == "n-high":
                for control in ("dark", "direct", "interrupted"):
                    rows[control] = exposure(a, track, spine[-1], control, roster)
        output["modes"][order] = rows
        output["intakes"][order] = roster
    return output


def mark_control():
    original = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    spine = original["spine"]
    differences = {}
    for order in ("standard", "reversed"):
        a = prepare(
            4, seed=SEED, placement=1, stock=1, reverse_priority=order == "reversed"
        )
        mask = a.mask.copy()
        mask[spine[-3]] |= 2
        a = replace(a, mask=mask)
        rows = {}
        for name, (length, turns) in SETTINGS.items():
            row = exposure(
                a, itinerary(a, spine, length, turns), spine[-1], "science", {}
            )
            baseline = original["modes"][order][name]
            assert set(row["flight"]) == set(baseline["flight"])
            rows[name] = dict(
                updatedFlight={
                    u: w for u, w in row["flight"].items() if w != baseline["flight"][u]
                },
                tasks=row["tasks"],
            )
        differences[order] = rows
    return differences


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--marker", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(
        mark_control() if args.marker else collect(),
        separators=(",", ":"),
        sort_keys=True,
    ).encode()
    path = HERE / ("labels.json.gz" if args.marker else "books.json.gz")
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Complete Level 4 native tracks and common detector checks reproduced.")
