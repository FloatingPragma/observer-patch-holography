"""Price a task at the angular receiver after the flight bank has settled."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
# Use a module name distinct from both acquisition scripts in this package.
from angular_aperture.acquire import ARMS, RING, SHUTTERS, SOURCE, collector
from sphere202 import Settlement, front_opening, peers
from continuation import reserve, advance_reserved


def base(radius, sector, turn):
    mesh, loc = front_opening(radius)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    _, _, _, routes = collector()
    for u, v in routes.items():
        hand[loc(u)] = peers(u).index(v)
    for j, u in enumerate(RING):
        hand[loc(u)] = peers(u).index(ARMS[j] if j == sector else RING[(j + turn) % 6])
        hand[loc(ARMS[j])] = peers(ARMS[j]).index(SHUTTERS[j])
    hand[loc(SOURCE)] = peers(SOURCE).index(RING[0])
    return mesh, loc, stock, hand


def words(bank):
    out = {}
    for i, h in enumerate(bank.a.names):
        for lane in (0, 1):
            u = 2 * i + lane
            if bank.debit[u] or bank.credit[u]:
                out[str(2 * h + lane)] = bank.words(u).tobytes().hex()
    return out


def flight(radius, sector, turn, aperture, emit, standard, challenge):
    mesh, loc, stock, hand = base(radius, sector, turn)
    stock[loc(SOURCE)] += int(emit)
    for j, u in enumerate(SHUTTERS):
        stock[loc(u)] = int(j % 3 == aperture)
    stock[loc(160)] = stock[loc(162)] = 0
    for u, v in ((160, 167), (167, 162), (185, 162)):
        hand[loc(u)] = peers(u).index(v)
    bank = Settlement(replace(mesh, stock=stock, hand=hand))
    bank.advance()
    assert bank.settled and not bank.credit[loc(162)] and not bank.credit[loc(185)]
    before = words(bank)
    bank = reserve(bank, {loc(160): standard + challenge, loc(185): 1})
    if standard:
        advance_reserved(bank, {loc(160): standard})
        assert bank.settled and before == words(bank)
    advance_reserved(bank, {loc(160): challenge}, limit=0)
    while not bank.settled and not bank.credit[loc(162)]:
        bank.advance(limit=1)
        assert bank.progress[0] < 65
    assert not bank.credit[loc(185)] and not bank.debit[loc(185)]
    advance_reserved(bank, {loc(185): 1}, limit=1)
    if not bank.debit[loc(185)]:
        bank.advance(limit=1)
    assert bank.debit[loc(185)] == 1
    return dict(capture=before, closed=words(bank))


def record():
    cases = {}

    def one(key, *args):
        cases[key] = flight(15, *args)
        assert cases[key] == flight(16, *args)

    for challenge in (0, 1, 2):
        for standard in (0, 1):
            one(f"standard/{standard}/{challenge}", 0, 1, 0, False, standard, challenge)
        for j in range(6):
            for t in (-1, 1):
                for a in (j % 3, (j + 1) % 3):
                    one(f"flight/{j}/{t}/{a}/{challenge}", j, t, a, True, 0, challenge)
    all_sites = {int(u) for b in cases.values() for u in b["closed"]}
    return dict(cases=cases, rosters={u: peers(u) for u in sorted(all_sites)})


def archive(result, name):
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / name
    if "--record" in sys.argv:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == data


if __name__ == "__main__":
    archive(record(), "books.json.gz")
    print("78 task-price exposures reproduced on both collars.")
