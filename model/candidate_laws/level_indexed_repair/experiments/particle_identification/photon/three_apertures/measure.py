"""Release one paid signal per sector and date the common detector's closing receipt."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from angular_aperture.acquire import (
    ARMS,
    RING,
    SHUTTERS,
    SOURCE,
    collector,
    physical_design,
)
from sphere202 import Settlement, front_opening, peers
from continuation import advance_reserved, reserve

MOUTHS = SHUTTERS[2:5]
BLOCK = RING[1]


def exposure(radius, sector, sense, opened, blocked, funded):
    terminal, _, clock, routes = collector()
    mesh, loc = front_opening(radius)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    assert not mesh.mask.any() and stock[loc(BLOCK)] == stock[loc(SOURCE)] == 1
    stock[loc(terminal)] = 0
    stock[loc(BLOCK)] = int(not blocked)
    for u in SHUTTERS:
        stock[loc(u)] = int(u in opened)
    for u, v in routes.items():
        hand[loc(u)] = peers(u).index(v)
    for j, (u, a, gate) in enumerate(zip(RING, ARMS, SHUTTERS)):
        next_site = a if j == sector else RING[(j + sense) % 6]
        hand[loc(u)] = peers(u).index(next_site)
        hand[loc(a)] = peers(a).index(gate)
    hand[loc(SOURCE)] = peers(SOURCE).index(RING[0])
    hand[loc(clock)] = peers(clock).index(terminal)
    stock[loc(SOURCE)] += funded
    bank = Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert bank.settled and bank.credit[loc(terminal)] <= 1
    assert not (
        bank.credit[loc(clock)] or bank.debit[loc(clock)] or bank.stock[mesh.sink]
    )
    before = int(bank.credit.sum())
    bank = reserve(bank, [loc(clock)])
    advance_reserved(bank, [loc(clock)], limit=1)
    if not bank.debit[loc(clock)]:
        bank.advance(limit=1)
    assert bank.credit.sum() == before + 1 and bank.debit[loc(clock)] == 1
    books = {
        u: bank.words(loc(u)).tobytes().hex()
        for u in physical_design()["rosters"]
        if bank.credit[loc(u)] or bank.debit[loc(u)]
    }
    assert sum(len(word) // 2 for word in books.values()) == 2 * (before + 1)
    return books


def run(radius):
    books = {}
    for sector, sense in product(range(6), (1, -1)):
        for mask in range(8):
            opened = {u for i, u in enumerate(MOUTHS) if (mask >> i) & 1}
            books[f"{sector}/{sense}/{mask}"] = exposure(
                radius, sector, sense, opened, True, True
            )
        books[f"{sector}/{sense}/released"] = exposure(
            radius, sector, sense, {MOUTHS[0], MOUTHS[2]}, False, True
        )
    for mask in range(8):
        opened = {u for i, u in enumerate(MOUTHS) if (mask >> i) & 1}
        books[f"dark/{mask}"] = exposure(radius, 0, 1, opened, True, False)
    return dict(**physical_design(), mouths=MOUTHS, block=BLOCK, books=books)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=int, default=15)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(args.radius), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Three-aperture releases, held pair and clock controls reproduced.")
