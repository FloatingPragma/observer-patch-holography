"""Acquire unmarked two-unit passages on the twelve physical corner rings."""

from collections import Counter
from dataclasses import replace
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "flags"))
from acquire import apparatus, Settlement
from geometry import neighbors, working
from sphere202 import peers as chart

LEVEL = 202
with gzip.open(HERE.parents[1] / "outlets/full/books.json.gz", "rt") as stream:
    sources = json.load(stream)["geometry"]["protectedSources"]
PROTECTED = {0, neighbors(LEVEL, 0)[1], *sources}


@cache
def opening(v, sign, wide):
    mesh, loc, ring, _ = apparatus(LEVEL, v, wide, False)
    assert all(h % 257 != 139 for h in PROTECTED.intersection(mesh.names))
    stock = np.zeros_like(mesh.stock)
    hand = mesh.hand.copy()
    for j, h in enumerate(ring):
        k = neighbors(LEVEL, h).index(ring[(j + sign) % 5])
        for lane in range(2):
            u = loc(2 * h + lane)
            stock[u] = 1
            hand[u] = k
    return replace(mesh, stock=stock, hand=hand), loc, ring


def roster(mesh, u):
    k = mesh.names.index(u // 2) * 2 + u % 2
    out = chart(u)
    incoming = [2 * mesh.names[i // 2] + int(i) % 2 for i in mesh.priority[k] if i >= 0]
    assert set(incoming) == {x for x in out if working(LEVEL, x // 2)}
    return dict(doors=out, incoming=incoming)


def record(mesh, loc, grants, through=None):
    stock = mesh.stock.copy()
    for u, n in Counter(grants).items():
        stock[loc(u)] += n
    bank = Settlement(replace(mesh, stock=stock))
    rounds = []
    while not bank.settled and (through is None or len(rounds) < through):
        before = bank.credit + bank.debit
        bank.advance(limit=1)
        frame = {}
        for k in np.flatnonzero(before != bank.credit + bank.debit):
            u = 2 * mesh.names[k // 2] + int(k) % 2
            fresh = bank.words(k)[int(before[k]) :].tobytes()
            for word in fresh:
                if word % 8 < 3 and mesh.near[k, word % 8] == mesh.sink:
                    assert not working(LEVEL, chart(u)[word % 8] // 2)
            frame[str(u)] = fresh.hex()
        rounds.append(frame)
        assert len(rounds) < 200
    return rounds


def acquire():
    result = {}
    for v in range(12):
        trials = {}
        rosters = {}
        for sign in (-1, 1):
            small, lookup, ring = opening(v, sign, 1)
            large, other, _ = opening(v, sign, 2)
            preparations = [(i,) for i in range(5)] + list(
                combinations_with_replacement(range(5), 2)
            )
            for places in preparations:
                grants = [2 * ring[i] for i in places]
                trial = record(small, lookup, grants)
                assert trial == record(large, other, grants)
                for frame in trial:
                    for u in frame.keys() - rosters.keys():
                        rosters[u] = roster(small, int(u))
                case = "/".join(map(str, (sign, *places)))
                trials[case] = trial
        result[v] = dict(ring=ring, rosters=rosters, trials=trials)
    return result


def compare_archive(data, name):
    path = HERE / name
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--record"]:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    compare_archive(acquire(), "flights.json.gz")
    print("Verified 360 two-unit and 120 single-unit releases on both collars.")
