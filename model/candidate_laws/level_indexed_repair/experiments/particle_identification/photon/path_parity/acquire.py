"""One unmarked emission reads one or both independently set native switches."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "routing"))
R = runpy.run_path(str(HERE.parent / "routing/acquisition.py"))
LOSS = runpy.run_path(str(HERE.parent / "loss/acquire.py"))
WIRE = (
    1861,
    1954,
    1959,
    1956,
    1981,
    1970,
    1975,
    1968,
    2017,
    1928,
    1935,
    1930,
    1947,
    1950,
    1949,
    1938,
    1943,
    1936,
    2033,
    1992,
    1999,
    1994,
    2011,
    2004,
)
CLOSE = {1898: 1903, 1861: 1862, 328: 369, 1850: 1835}
PROTOCOLS = {"parallel": (0, 0), "conditional": (1, 0), "serial": (1, 1)}
SOURCE = 1940


def book(bank):
    return {
        2 * bank.a.names[i // 2] + i % 2: bank.words(i).tobytes().hex()
        for i in range(bank.a.sink)
        if bank.credit[i] or bank.debit[i]
    }


def exposure(radius, mounting, selector, a, b, emit):
    mesh, loc = R["instrument"](radius, (0, selector, a, b), None)
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    for u, v in zip(WIRE, WIRE[1:]):
        hand[loc(u)] = R["peers"](u).index(v)
    for meter, closer in CLOSE.items():
        hand[loc(closer)] = R["peers"](closer).index(meter)
        stock[loc(meter)] = 0
    stock[loc(1898)], stock[loc(1861)] = PROTOCOLS[mounting]
    stock[loc(SOURCE)] += emit
    bank = R["Settlement"](replace(mesh, hand=hand, stock=stock)).advance()
    science = book(bank)
    assert not bank.a.mask.any() and not bank.stock[mesh.sink]
    assert all(bank.credit[loc(u)] == bank.debit[loc(u)] == 0 for u in CLOSE.values())
    grants = {loc(c): 1 for c in CLOSE.values()}
    child = LOSS["reserve"](bank, grants)
    LOSS["advance_reserved"](child, grants, limit=0)
    for c in CLOSE.values():
        assert LOSS["attempt"](child, loc(c))
    return {"science": science, "closed": book(child)}


def acquire(radius):
    trials = {}
    roster = {}
    for mounting, s, a, b, emit in product(
        PROTOCOLS, range(2), range(2), range(2), range(2)
    ):
        k = f"{mounting}/{s}/{a}{b}/{emit}"
        data = exposure(radius, mounting, s, a, b, emit)
        for u in data["closed"]:
            roster[u] = R["peers"](u)
        trials[k] = data
    return {"trials": trials, "rosters": roster, "close": CLOSE, "wire": WIRE}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(16)
    assert data == acquire(17)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("48 source, gate and control exposures match on both physical collars.")
