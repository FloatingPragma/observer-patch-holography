"""Independently admit a single free signal against two paid reference inputs."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
NUM = run_path(str(HERE.parent / "number/acquire.py"))
LAB = NUM["LAB"]
MOUNT = NUM["MOUNT"]
MIX = 1676
A, B = LAB["SOURCES"]
SETTINGS = ((42, 0), (13, 0), (0, 0), (2, 1))
METERS = (1301, 1311, 1291)
CLOSERS = (1394, 1308, 1294)


def capture(bank, loc, near):
    result = {}
    for u, i in loc.items():
        if bank.debit[i] or bank.credit[i]:
            words = bank.words(i).tobytes()
            for w in words:
                if w % 8 < 3:
                    v = near[u][w % 8]
                    assert v in loc or (v == 1306 and u in METERS)
            result[str(u)] = words.hex()
    return result


def measure(radius, word, turn, count, signal, reference_prefix=None):
    mesh, loc, near = LAB["geometry"](radius)
    hands, stock = mesh.hand.copy(), mesh.stock.copy()
    for u, k in LAB["hands_for"](near, word).items():
        hands[loc[u]] = k
    hands[loc[1283]] = (hands[loc[1283]] + turn) % 3
    side = near[A].index(MIX)
    other = [near[A][(side + i) % 3] for i in (1, 2)]
    hands[loc[A]] = (side + int(count != 2)) % 3
    if count:
        stock[[loc[u] for u in other]] = 0
    closing = {loc[u]: 4 for u in CLOSERS}
    # Start the free release at the source lane. The initial visit has no payable job.
    cold = LAB["Settlement"](replace(mesh, hand=hands, stock=stock, mask=mesh.mask * 0))
    cold.advance(limit=1)
    assert (
        not cold.credit.any()
        and not cold.debit.any()
        and cold.progress[0] % 2 == loc[B] % 2
    )
    bank = LAB["reserve"](cold, {**closing, loc[A]: 4, loc[B]: 1})
    if count:
        LAB["advance_reserved"](bank, {loc[A]: count + 2}, limit=0)
        MOUNT(bank, [loc[A]] * (count + 2))
    assert bank.credit[loc[MIX]] == count and bank.debit[loc[MIX]] == 0
    expect = mesh.stock.copy()
    expect[loc[MIX]] += count
    ready = hands.copy()
    ready[loc[A]] = (side + 1) % 3
    assert np.array_equal(bank.stock, expect) and np.array_equal(bank.hand, ready)
    before = capture(bank, loc, near)
    if reference_prefix is not None:
        assert count == 2 and signal
        bank.advance()
        assert bank.stock[mesh.sink] == 2
        assert capture(bank, loc, near) == reference_prefix
    LAB["advance_reserved"](bank, [loc[B]] if signal else [])
    assert bank.settled and bank.stock[mesh.sink] == count + signal
    science = capture(bank, loc, near)
    LAB["advance_reserved"](bank, closing, limit=0)
    MOUNT(bank, [loc[u] for u in CLOSERS for _ in range(3)])
    closed = capture(bank, loc, near)
    return dict(before=before, science=science, closed=closed), {
        k: near[int(k)] for k in closed
    }


def run(radius):
    cases, doors = {}, {}
    for word, turn in SETTINGS:
        for count, signal, late in [(n, b, 0) for n in range(3) for b in (0, 1)] + [
            (2, 1, 1)
        ]:
            prefix = cases[f"{word}/2/0/0"]["science"] if late else None
            row, edges = measure(radius, word, turn, count, signal, prefix)
            cases[f"{word}/{count}/{signal}/{late}"] = row
            doors.update(edges)
    return dict(settings=SETTINGS, cases=cases, doors=doors)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = run(24)
    assert data == run(25)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("28 complete collection windows reproduced on both physical collars.")
