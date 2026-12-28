"""Run one actual surplus through the selected physical cells under ordinary service."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
import numpy as np

from design import HERE, gates, peers
from sphere202 import front_opening
from engine import Settlement

LAYOUT = json.loads((HERE / "layout.json").read_text())
CELLS, PORTS, OUTSIDE = (LAYOUT[k] for k in ("cells", "ports", "adjacent"))
SOURCES = (OUTSIDE[0][PORTS[0][0]], OUTSIDE[0][PORTS[0][1]], OUTSIDE[1][PORTS[1][1]])
METERS = (OUTSIDE[2][PORTS[2][2]], OUTSIDE[3][PORTS[3][2]], OUTSIDE[3][PORTS[3][3]])
assert len(set(SOURCES + METERS)) == 6


def paths():
    rails = {}
    for (prev, pin, next_cell, pout), middle in LAYOUT["wires"]:
        i = PORTS[prev][2 + gates[prev].index(pin)]
        j = PORTS[next_cell][gates[next_cell].index(pout)]
        rails[prev, next_cell] = [CELLS[prev][i], *middle, CELLS[next_cell][j]]
    return rails


def instrument(radius, switches, partial):
    mesh, loc = front_opening(radius)
    stock = np.array(mesh.active, dtype=np.int32)
    hand = np.zeros_like(mesh.hand)
    for source, i, k in zip(SOURCES, (0, 0, 1), (0, 1, 1)):
        hand[loc(source)] = peers(source).index(CELLS[i][PORTS[i][k]])
    for rail in paths().values():
        for u, v in zip(rail[1:-1], rail[2:]):
            hand[loc(u)] = peers(u).index(v)
    for i, (ring, exterior, pair) in enumerate(
        zip(CELLS, OUTSIDE, LAYOUT["settingPairs"])
    ):
        changes = [k for k in range(6) if pair[0][k] != pair[1][k]]
        assert len(changes) == 2
        for k, u in enumerate(ring):
            local = (ring[(k - 1) % 6], ring[(k + 1) % 6], exterior[k])
            assert all(
                peers(u)[(peers(u).index(local[0]) + j) % 3] == local[j]
                for j in range(3)
            )
            on = switches[i]
            if partial is not None and partial[0] == i:
                on = k == changes[partial[1]]
            hand[loc(u)] = peers(u).index(local[pair[int(on)][k]])
    return replace(mesh, stock=stock, hand=hand), loc


def acquire(radius, switches, partial, position):
    mesh, loc = instrument(radius, switches, partial)
    stocks = mesh.stock.copy()
    stocks[loc(SOURCES[position])] += 1
    bank = Settlement(replace(mesh, stock=stocks))
    physical = set(SOURCES + METERS).union(*CELLS, *paths().values())
    stop = [loc(u) for u in METERS]
    while not bank.credit[stop].any():
        assert bank.progress[0] < 140 and not bank.settled
        bank.advance(limit=1)
    rows = {
        u: bank.words(loc(u)).tobytes().hex()
        for u in sorted(physical)
        if bank.credit[loc(u)] or bank.debit[loc(u)]
    }
    assert sum(len(bytes.fromhex(w)) for w in rows.values()) == 2 * int(sum(bank.debit))
    assert (bank.credit[stop] == (bank.credit[stop] != 0)).all() and bank.credit[
        stop
    ].sum() == 1
    return rows


def measure():
    raw = {}
    modes = [(s, None, "".join(map(str, s))) for s in product(range(2), repeat=4)]
    for i, j in product(range(4), range(2)):
        modes.append(((0,) * 4, (i, j), f"partial-{i}-{j}"))
    for switches, partial, key in modes:
        for p in range(3):
            a = acquire(16, switches, partial, p)
            assert a == acquire(17, switches, partial, p)
            raw[f"{key}/{p}"] = a
    support = set(SOURCES + METERS).union(*CELLS, *paths().values())
    return dict(
        sources=SOURCES,
        meters=METERS,
        cells=CELLS,
        doors={u: peers(u) for u in sorted(support)},
        trials=raw,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    packet = json.dumps(measure(), separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if opt.record:
        path.write_bytes(gzip.compress(packet, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == packet
    print("Matched 72 native exposures at both exact physical collars.")
