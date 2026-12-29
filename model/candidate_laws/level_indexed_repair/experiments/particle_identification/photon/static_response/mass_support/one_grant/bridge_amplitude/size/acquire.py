"""Test every four-door prefix on the actual twelve-station guide, through four paid intervals."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))["BASE"]
S, SERVICE = BASE["S"], BASE["SERVICE"]
RING = (
    32670721,
    33358336,
    33363969,
    33360896,
    32674305,
    32674310,
    32674307,
    32676868,
    32676871,
    32676866,
    32670725,
    32670726,
)
METERS = (33363974, 33360903)
MOTORS = (33363971, 33360898)
SPAN = 4


def acquire(width):
    mesh, ids, _ = BASE["BENCH"]["API"]["LAB"]["apparatus"](width)
    inverse = {v: k for k, v in ids.items()}

    def neighbours(u):
        return [inverse[int(v)] for v in mesh.near[ids[u]]]

    n = len(RING)
    sides = []
    for i, u in enumerate(RING):
        near = neighbours(u)
        assert set(near) & set(RING) == {RING[i - 1], RING[(i + 1) % n]}
        (side,) = set(near) - set(RING)
        sides.append(side)
    assert tuple(sides[2:4]) == METERS
    for m, d in zip(MOTORS, METERS, strict=True):
        assert set(neighbours(m)) & (set(RING) | set(MOTORS) | set(METERS)) == {d}
    homes = list(
        dict.fromkeys(
            [*RING, *sides, *MOTORS, *(v for m in MOTORS for v in neighbours(m))]
        )
    )
    local = [ids[u] for u in homes]
    chart = {
        str(u): [
            [inverse.get(int(v), -1) for v in mesh.near[ids[u]]],
            [inverse.get(int(v), -1) for v in mesh.priority[ids[u]] if v >= 0],
        ]
        for u in homes
    }
    ring = [ids[u] for u in RING]
    meters, motors = ([ids[u] for u in group] for group in (METERS, MOTORS))
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    stock[ring[:-1] + motors] = 1
    for u, v in zip(MOTORS, METERS, strict=True):
        hand[ids[u]] = neighbours(u).index(v)
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    words = {}

    def shoot(cold, s):
        funding = {m: 3 * (SPAN + 1) for m in motors}
        budget = dict(funding)
        if s is not None:
            budget[ring[s]] = 1
        b = S.reserve(cold, budget)
        S.advance_reserved(b, funding, limit=0)
        beat = [m for m in motors for _ in range(3)]
        pay = SERVICE["mounted"]
        assert pay(b, beat) == 0 and all(b.credit[u] == 1 for u in meters)
        if s is not None:
            S.advance_reserved(b, {ring[s]: 1}, limit=0)
        for _ in range(SPAN):
            active = [u for u in ring[:-1] if b.stock[u] > 1]
            assert len(active) <= 1 and pay(b, beat + active) == 0
        assert not b.remaining and b.debit[ring[-1]] == 0
        raw = [b.words(u).tobytes() for u in local]
        assert sum(map(len, raw)) == int((b.debit + b.credit).sum())
        return [words.setdefault(t, len(words)) for t in raw]

    groups = {}
    for tail in ("exit", "right"):
        runs = []
        for prefix in product(range(3), repeat=4):
            # The three letters encode the LAST paid physical neighbour, exactly
            # as in the six-ring recurrent enrollment. Present ready doors rotate.
            previous = (*prefix, *([2 if tail == "exit" else 1] * (n - 4)))
            for i, (u, arrow) in enumerate(zip(RING, previous, strict=True)):
                sides_here = (RING[i - 1], RING[(i + 1) % n], sides[i])
                hand[ids[u]] = (neighbours(u).index(sides_here[arrow]) + 1) % 3
            cold = S.Settlement(replace(mesh, hand=hand.copy())).advance()
            assert cold.settled and not (cold.credit + cold.debit).any()
            if not runs:
                blank = shoot(cold, None)
                direct = []
            # One paid nearest source on each detector with its own door aimed there.
            if not direct and all(
                neighbours(RING[i])[int(hand[ring[i]])] == sides[i] for i in (2, 3)
            ):
                direct = [shoot(cold, s) for s in (2, 3)]
            runs.append([shoot(cold, s) for s in (0, 1)])
        assert len(direct) == 2
        groups[tail] = dict(blank=blank, direct=direct, runs=runs)
    return dict(
        ring=RING,
        meters=METERS,
        motors=MOTORS,
        sides=sides,
        homes=homes,
        chart=chart,
        groups=groups,
        words=[w.hex() for w in words],
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = acquire(4)
    assert result == acquire(6)
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "level202.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("The 12-station mounting reproduced every prefix on both Level 202 collars.")
