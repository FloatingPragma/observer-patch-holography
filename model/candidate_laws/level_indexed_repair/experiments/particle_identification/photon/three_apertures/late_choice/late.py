"""Put the shutter funding after the actual launch, on the same Level 202 experiment."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
APERTURE = HERE.parent
args = sys.argv[1:]
lab = run_path(str(APERTURE / "measure.py"))
SOURCE, RING, ARMS, SHUTTERS, MOUTHS = [
    lab[x] for x in ("SOURCE", "RING", "ARMS", "SHUTTERS", "MOUTHS")
]
terminal, _, clock, routes = lab["collector"]()
roster = lab["physical_design"]()["rosters"]


def pages(bank, loc):
    return {
        str(u): bank.words(loc(u)).tobytes().hex()
        for u in roster
        if bank.credit[loc(u)] or bank.debit[loc(u)]
    }


def launch(radius, sector, sense, funded):
    mesh, loc = lab["front_opening"](radius)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    assert not mesh.mask.any()
    stock[loc(terminal)] = stock[loc(lab["BLOCK"])] = 0
    for u in SHUTTERS:
        stock[loc(u)] = 0
    for u, v in routes.items():
        hand[loc(u)] = lab["peers"](u).index(v)
    for j, (u, branch, mouth) in enumerate(zip(RING, ARMS, SHUTTERS, strict=True)):
        v = branch if j == sector else RING[(j + sense) % len(RING)]
        hand[loc(u)] = lab["peers"](u).index(v)
        hand[loc(branch)] = lab["peers"](branch).index(mouth)
    hand[loc(SOURCE)] = lab["peers"](SOURCE).index(RING[0])
    hand[loc(clock)] = lab["peers"](clock).index(terminal)
    stock[loc(SOURCE)] += funded
    bank = lab["Settlement"](replace(mesh, stock=stock, hand=hand))
    if funded:
        for _ in range(2):
            bank.advance(limit=1)
            if bank.debit[loc(SOURCE)]:
                break
        assert bank.debit.sum() == bank.credit.sum() == 1
        assert bank.debit[loc(SOURCE)] == bank.credit[loc(RING[0])] == 1
    else:
        bank.advance()
        assert not bank.debit.sum()
    return bank, loc


def choose(bank, loc, mask):
    opened = [loc(u) for j, u in enumerate(MOUTHS) if mask & (1 << j)]
    assert not any(bank.stock[u] or bank.credit[u] for u in opened)
    child = lab["reserve"](bank, [*opened, loc(clock)])
    lab["advance_reserved"](child, opened)
    assert child.settled and not child.debit[loc(clock)]
    lab["advance_reserved"](child, [loc(clock)], limit=1)
    if not child.debit[loc(clock)]:
        child.advance(limit=1)
    assert child.debit[loc(clock)] == 1
    return pages(child, loc)


def run():
    assert args in ([], ["--record"])
    original = json.loads(gzip.decompress((APERTURE / "books.json.gz").read_bytes()))[
        "books"
    ]
    result = {}
    for radius in (15, 16):
        readings = {}
        for sector, sense in product(range(6), (1, -1)):
            bank, loc = launch(radius, sector, sense, True)
            prefix = pages(bank, loc)
            assert set(prefix) == {str(SOURCE), str(RING[0])}
            for mask in range(8):
                key = f"{sector}/{sense}/{mask}"
                row = choose(bank, loc, mask)
                assert original[key] == row
                readings[key] = {
                    "launch": prefix,
                    "opened": [u for j, u in enumerate(MOUTHS) if mask & 1 << j],
                    "pages": row,
                }
        bank, loc = launch(radius, 0, 1, False)
        for mask in range(8):
            key = f"dark/{mask}"
            row = choose(bank, loc, mask)
            assert original[key] == row
            readings[key] = {
                "launch": {},
                "opened": [u for j, u in enumerate(MOUTHS) if mask & 1 << j],
                "pages": row,
            }
        result[str(radius)] = readings
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "late.json.gz"
    if args and not archive.exists():
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "192 post-launch shutter exposures and 16 blanks reproduce every published 55-observer ticket word."
    )


if __name__ == "__main__":
    assert __debug__
    run()
