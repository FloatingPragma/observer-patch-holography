"""Calibrate common-rail input occupation before unmarked free collector runs."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "memory/native.py"))
MOUNT = runpy.run_path(str(HERE.parents[1] / "resonance/acquire.py"))["permit"]
MUX = 1676
CLOSERS = (1394, 1308)
DETECTORS = LAB["DETECTORS"]


def take(radius, device, opening, letter, n):
    mesh, loc, near = LAB["instrument"](radius, device, opening, letter, "00")
    source = LAB["SOURCES"]["AB".index(letter)]
    side = near[source].index(MUX)
    others = [near[source][(side + i) % 3] for i in (1, 2)]
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    hand[loc[source]] = (side + (n != 2)) % 3
    if n:
        stock[[loc[v] for v in others]] = 0
    cold = LAB["Settlement"](replace(mesh, hand=hand, stock=stock, mask=mesh.mask * 0))
    entries = n + 2 if n else 0
    closing = {loc[u]: 4 for u in CLOSERS}
    b = LAB["reserve"](cold, {**closing, loc[source]: entries})
    if entries:
        LAB["advance_reserved"](b, {loc[source]: entries}, limit=0)
        MOUNT(b, [loc[source]] * entries)
    assert b.credit[loc[MUX]] == n and b.debit[loc[MUX]] == 0
    # All working stocks and ready sides at the release cut are the same
    # across doses, apart from the n extra units at the junction.
    standard = mesh.stock.copy()
    standard[loc[MUX]] += n
    common = mesh.hand.copy()
    common[loc[source]] = (side + 1) % 3
    assert np.array_equal(b.stock, standard) and np.array_equal(b.hand, common)
    before = LAB["words"](b, loc, near)
    b.advance()
    assert b.settled and b.stock[mesh.sink] == n
    science = LAB["words"](b, loc, near)
    if n == 1:
        # Delete the two paid priming side contacts. What remains on *every*
        # original downstream station must equal its archived unmarked input.
        old = LAB["archived"](device, opening, letter)
        original = {
            s: bytes(w & 7 for w in bytes.fromhex(t)).hex() for s, t in old.items()
        }
        flight = {}
        for s, t in science.items():
            u = int(s)
            skip = 2 if u == source else int(u in others)
            if t[2 * skip :]:
                flight[s] = t[2 * skip :]
        assert original == flight
    at = [int(b.credit[loc[u]]) for u in DETECTORS]
    LAB["advance_reserved"](b, closing, limit=0)
    MOUNT(b, [loc[u] for u in CLOSERS for _ in range(3)])
    assert [b.credit[loc[u]] for u in DETECTORS] == [j + 1 for j in at]
    closed = LAB["words"](b, loc, near)
    return dict(before=before, science=science, closed=closed), {
        k: near[int(k)] for k in closed
    }


def acquire(radius):
    cases, doors = {}, {}
    for device in ("primary", "held"):
        for opening in LAB["WORDS"]:
            for letter in ("A", "B"):
                for n in range(3):
                    key = f"{device}/{opening}/{letter}/{n}"
                    cases[key], near = take(radius, device, opening, letter, n)
                    doors.update(near)
    return dict(cases=cases, doors=doors)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit(
            "Run with assertions enabled. --record creates a missing archive."
        )
    result = acquire(12)
    assert result == acquire(13)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("48 common-rail runs matched on both Level 202 collars.")
