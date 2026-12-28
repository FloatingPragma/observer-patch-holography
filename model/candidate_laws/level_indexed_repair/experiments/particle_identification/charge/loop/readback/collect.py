"""One paid return from a capture, with matched local and bypass controls."""

import argparse
from dataclasses import replace
from functools import cache
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native import (  # noqa: E402
    X,
    Y,
    ARMS,
    GATES,
    RIGHT,
    SITES,
    Q,
    DRAINS,
    PATHS,
    physical,
    measure,
)

D, J = 32670746, 32674310
LAUNCHERS = tuple(row[0] for row in RIGHT)
FAR = (
    (D, 32670741, 32670742, 32670739, 32676876, 32676889, 32676894, 32676893, 32676882),
    (
        D,
        32670731,
        32670820,
        32670845,
        32670834,
        32670839,
        32670832,
        32670737,
        32676872,
        32676879,
        32676874,
        32676891,
        32676884,
        32676887,
        32676882,
    ),
)
BACK = (
    32676882,
    32674317,
    32674318,
    32674315,
    32674404,
    32674429,
    32674418,
    32674325,
    32674326,
)
OUT = ((32674305, J), (32674309, J), (32674330, 32674335, 32674328, 32674307, J))
SOURCES = sorted({u for path in RIGHT for u in path} | {GATES[1][1]})


def routes(left, long, bypass):
    return (
        *RIGHT,
        GATES[1],
        ARMS[0][1:],
        ARMS[1][1:],
        (X, ARMS[left][1]),
        (Y, D),
        *[r[1:] for r in FAR],
        (D, FAR[long][1]),
        BACK,
        (BACK[-1], 32674325 if bypass else 32674323),
        *OUT,
    )


@cache
def prepare(width, reverse):
    parked = set(SITES)
    for path in routes(0, 0, 0):
        parked.update(path[:-1])
    parked.remove(D)
    assert D not in SITES and J not in parked and not parked.intersection(DRAINS)
    cover = parked | {J, D}
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    mesh = physical.native_map(cover)
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(mesh.names) for b in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    for u in parked:
        stock[ids[u]] = 1
    priority = mesh.priority if reverse else np.sort(mesh.near, axis=1)
    priority[priority == mesh.sink] = -1
    return replace(mesh, stock=stock, priority=priority), ids, sorted(parked)


def record(width):
    rosters = [{}, {}]
    results = {}
    for rev, arm, long, bypass, marks in product(range(2), repeat=5):
        mesh, ids, parked = prepare(width, rev)
        hand, mask = mesh.hand.copy(), mesh.mask.copy()
        directions = {}
        for path in routes(arm, long, bypass):
            for u, v in zip(path, path[1:]):
                assert directions.setdefault(u, v) == v
                hand[ids[u]] = physical.chart(u).index(v)
        assert set(directions) <= set(parked) | {D}
        if marks:
            for bit, u in enumerate((*LAUNCHERS, 32670744, 32670748)):
                mask[ids[u]] = 1 << bit
        cold = physical.Settlement(replace(mesh, hand=hand, mask=mask)).advance()
        cases = {}
        for source in [None, D, *(LAUNCHERS if marks else SOURCES)]:
            bank, flight = measure(
                cold, ids, [] if source is None else [source], rosters[rev]
            )
            charged, query = measure(bank, ids, [D], rosters[rev])
            assert all(charged.stock[ids[u]] == 1 for u in SITES)
            _, probe = measure(charged, ids, sorted(SITES), rosters[rev])
            key = str(source) if source else "blank"
            cases[key] = dict(flight=flight, query=query, probe=probe)
        results[f"{rev}/{arm}/{long}/{bypass}/{marks}"] = cases
    return dict(
        rosters=rosters,
        support=sorted(Q),
        sites=sorted(SITES),
        outlets=sorted(DRAINS),
        paths=PATHS,
        parked=parked,
        shots=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    first = record(5)
    assert first == record(8)
    raw = json.dumps(first, sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "books.json.gz"
    if args.record:
        with destination.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == raw
    print(sum(map(len, first["shots"].values())), "trials matched on both collars")
