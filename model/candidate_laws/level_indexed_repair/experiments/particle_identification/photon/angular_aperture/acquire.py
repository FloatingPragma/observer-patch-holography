"""Acquire mark-free shutter and clock receipts with the registered native law."""

from collections import deque
from dataclasses import replace
from functools import cache
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import Settlement, distances, front_opening, peers
from continuation import reserve, advance_reserved


RING = (2035, 2038, 2037, 2042, 2047, 2044)
ARMS = tuple(next(w for w in peers(u) if w not in RING) for u in RING)
SOURCE = ARMS[0]
SHUTTERS = tuple(peers(a)[(peers(a).index(r) + 1) % 3] for a, r in zip(ARMS, RING))
MASKS = {
    **{str(i): (i, i + 3) for i in range(3)},
    "open": tuple(range(6)),
    "closed": (),
    "alternate": (0, 2, 4),
}


@cache
def collector():
    # Use one final physical link regardless of the open shutter. Neither the
    # closing-clock payer nor any other shutter can be an intermediate relay.
    pool = {2 * h + lane for h in distances(12) for lane in (0, 1)}
    excluded = set(RING + ARMS + SHUTTERS)
    choices = sorted(pool - excluded)
    for terminal in choices:
        if any(v not in pool - excluded for v in peers(terminal)):
            continue
        last, clock, _ = peers(terminal)
        remaining = pool - excluded - {terminal, clock}
        toward = {last: terminal}
        queue = deque([last])
        while queue:
            u = queue.popleft()
            for v in peers(u):
                if v in remaining and v not in toward:
                    toward[v] = u
                    queue.append(v)
        routes = {}
        for gate in SHUTTERS:
            access = [v for v in peers(gate) if v in toward]
            if not access:
                break
            u = gate
            w = min(access)
            while u != terminal:
                routes[u] = w
                u = w
                if u != terminal:
                    w = toward[u]
        else:
            return terminal, last, clock, routes
    raise ValueError("No common receiving link")


@cache
def physical_design():
    terminal, last, clock, routes = collector()
    for j, u in enumerate(RING):
        incoming = RING[j - 1]
        assert peers(u)[(peers(u).index(incoming) + 1) % 3] == RING[(j + 1) % 6]
    assert len(set(RING + ARMS + SHUTTERS)) == 18
    sites = set(RING + ARMS + SHUTTERS) | {terminal, last, clock} | set(routes)
    return dict(
        ring=RING,
        arms=ARMS,
        shutters=SHUTTERS,
        source=SOURCE,
        terminal=terminal,
        last=last,
        clock=clock,
        rosters={u: peers(u) for u in sorted(sites)},
    )


def run(radius, sector, sense, aperture, funded):
    terminal, last, clock, routes = collector()
    mesh, loc = front_opening(radius)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    assert not mesh.mask.any()
    stock[loc(terminal)] = 0
    for j, shutter in enumerate(SHUTTERS):
        stock[loc(shutter)] = int(j in MASKS[aperture])
    stock[loc(SOURCE)] += int(funded)
    for u, v in routes.items():
        hand[loc(u)] = peers(u).index(v)
    for j, (u, a, gate) in enumerate(zip(RING, ARMS, SHUTTERS)):
        hand[loc(u)] = peers(u).index(a if j == sector else RING[(j + sense) % 6])
        hand[loc(a)] = peers(a).index(gate)
    # The source's one payout enters the same ring position in every shot.
    # On a return through that arm its next ordinary ready side faces shutter 0.
    hand[loc(SOURCE)] = peers(SOURCE).index(RING[0])
    hand[loc(clock)] = peers(clock).index(terminal)
    bank = Settlement(replace(mesh, stock=stock, hand=hand))
    bank.advance()
    assert bank.settled and bank.credit[loc(terminal)] <= 1
    assert bank.credit[loc(clock)] == bank.debit[loc(clock)] == 0
    before = int(bank.credit.sum())
    bank = reserve(bank, {loc(clock): 1})
    advance_reserved(bank, {loc(clock): 1}, limit=1)
    if bank.debit[loc(clock)] == 0:
        bank.advance(limit=1)
    assert int(bank.credit.sum()) == before + 1 and bank.debit[loc(clock)] == 1
    cfg = physical_design()
    words = {
        u: bank.words(loc(u)).tobytes().hex()
        for u in cfg["rosters"]
        if bank.debit[loc(u)] or bank.credit[loc(u)]
    }
    assert sum(len(bytes.fromhex(s)) for s in words.values()) == 2 * (before + 1)
    return words


def acquire():
    books = {}
    for sector, sense, a in product(range(6), (1, -1), MASKS):
        key = f"{sector}/{sense}/{a}"
        words = run(15, sector, sense, a, True)
        assert words == run(16, sector, sense, a, True)
        books[key] = words
    for a in MASKS:
        words = run(15, 0, 1, a, False)
        assert words == run(16, 0, 1, a, False)
        books["dark/" + a] = words
    return dict(**physical_design(), apertures=MASKS, books=books)


if __name__ == "__main__":
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(path.read_bytes())
    print("Matched 78 native shutter exposures on both Level 202 collars.")
