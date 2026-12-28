"""Acquire two finite periodic pulse sources at one receiving station."""

from dataclasses import replace
import argparse
import gzip
import json
from pathlib import Path
import random
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import Settlement, distances, front_opening, peers  # noqa: E402

W, S, R = 2035, 2044, 2038
N = 55
PREFIX = 25


def experiments():
    for reader_side in (0, 1, 2):
        for source in ("divider", "reservoir"):
            for pump, reference in (
                (True, True),
                (True, False),
                (False, True),
                (False, False),
            ):
                for emitter_side in (2, 0, 1) if pump and reference else (2,):
                    yield source, pump, reference, emitter_side, reader_side


def acquire(radius, source, pump, reference, emitter_side, reader_side):
    mesh, loc = front_opening(radius)
    assert S in peers(W) and R in peers(W) and W in peers(S)
    stock = np.zeros_like(mesh.stock)
    amounts = {
        S: N if source == "reservoir" else 1,
        W: N if pump else 0,
        R: N if reference else 0,
    }
    for home, amount in amounts.items():
        stock[loc(home)] = amount
    hand = mesh.hand.copy()
    for i in range(mesh.sink):
        home = 2 * mesh.names[i // 2] + i % 2
        hand[i] = random.Random(743 * home + 25).randrange(3)
    hand[loc(S)], hand[loc(W)] = emitter_side, reader_side
    bank = Settlement(replace(mesh, stock=stock, hand=hand))
    bank.advance(limit=PREFIX)
    assert not bank.stock[mesh.sink]
    written = np.flatnonzero(bank.debit + bank.credit)
    pages = {}
    depth = distances(radius)
    for i in written:
        home = mesh.names[i // 2]
        assert home in depth and depth[home] < radius - 1
        u = 2 * home + int(i % 2)
        assert [mesh.address(v) for v in mesh.near[i]] == [
            [str(v // 2), v % 2] for v in peers(u)
        ]
        pages[u] = bank.words(i).tobytes().hex()
    return pages


def run():
    cases = {}
    for source, pump, reference, emitter_side, reader_side in experiments():
        setting = (source, pump, reference, emitter_side, reader_side)
        name = f"{source}/{int(pump)}{int(reference)}/{emitter_side}/{reader_side}"
        cases[name] = acquire(12, *setting)
        assert cases[name] == acquire(13, *setting)
    sites = sorted({u for case in cases.values() for u in case})
    # Move unused source money to distinct, immobile remote deposits in each
    # control. Their registers were untouched by every paid prefix.
    remote = []
    base = 43 * 4**200
    for j in range(300):
        home = base + j
        if home % 257 != 139 and 2 * home not in sites:
            remote.append(str(2 * home))
        if len(remote) == 3 * N:
            break
    return dict(doors={u: peers(u) for u in sites}, remote=remote, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print("Both physical collars reproduce every archived pulse train.")
