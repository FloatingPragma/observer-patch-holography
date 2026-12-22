"""Move a stored unit before launching the very same pair of clocks."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import pairwise
from math import prod
import gzip

import numpy as np
from ...openwave import loop
from ...quantum.instrument import Branch, event
from . import release, reader
from .candidate import Counterturn

NEAR = (7, 16)
FAR = (12, 13)
CONTACT = (4, 7)
ROUTES = ((12, 17, 7), (13, 14, 10, 11, 16))


def prepare(edge):
    if edge not in (NEAR, FAR, CONTACT):
        raise ValueError("Unknown placement")
    loads = np.ones(20, int)
    loads[0], loads[1] = 2, 0
    loads[list(edge)] = [0, 2]
    sim = Counterturn(loads, *release.flight.apparatus()[0])
    sim.reserve2.fill(6)
    sim.reserve2[1] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    replies = []
    chance = 1.0

    def ask(pair, strict=False, pay=True):
        nonlocal chance
        i, j = pair
        kind = "load" if strict else "reserve"
        op = event(sim, sorted(pair), int(i > j), kind)
        chosen = (0, 0, 2, 2, 4, 4) if strict else (0, 0)
        row, data = sim.compare(op, Branch(chosen))
        expected = "strict" if strict else ("transferred" if pay else "empty_reserve")
        assert row["outcome"] == expected
        chance *= prod(r["probabilities"][x] for r, x in zip(data, chosen, strict=True))
        replies.append((tuple(sorted(pair)), tuple(r["answer"] for r in data)))

    ask(edge, True)
    if edge == CONTACT:
        ask((7, 16))
    else:
        ask(FAR if edge == NEAR else NEAR, pay=False)
        for route in ROUTES:
            for pair in pairwise(route):
                ask(pair, pay=edge == FAR)
        ask((7, 4))
    ask((16, 6))
    original = release.opening(3, True)
    assert np.array_equal(sim.load, original.load)
    assert np.array_equal(sim.reserve2, original.reserve2)
    assert (sim.electric**2).sum() == 1 and sim.electric[event(sim, edge, 0).index] == 1
    assert sim.total() == original.total() + 2 and chance > 0
    np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, atol=2e-12, rtol=0)
    np.testing.assert_allclose(
        sim.axes[[0, 1]], original.axes[[0, 1]], atol=2e-12, rtol=0
    )
    return sim, chance, replies


def sensitivity(edge):
    sim, _, _ = prepare(edge)
    pay = event(sim, [0, 1], 1, "reserve")
    assert sim.compare(pay, Branch((0, 0)))[0]["outcome"] == "transferred"

    def step(a, b):
        mark = loop.move(sim, a, b, 1)
        return sim.compare(mark, Branch((0, 0)))[0]

    assert step(0, 4)["outcome"] == "odd"
    assert sim.load[4] == 2
    probe = step(4, 7)
    if edge == CONTACT:
        assert probe["outcome"] == "odd" and sim.load[7] == 2
        assert step(7, 4)["outcome"] == "odd"
    else:
        assert probe["outcome"] == "insufficient_reserve" and sim.load[4] == 2
    assert step(4, 0)["outcome"] == "odd"
    end, tags = sim.compare(event(sim, [0, 1], 0), Branch((0, 0)))
    assert end["outcome"] == "strict" and np.all(sim.load == 1)
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    return probe["outcome"], probe["after"]["reserve2"], tags[-1]["probabilities"][4]


def match(i):
    encoded = []
    for edge in (NEAR, FAR):
        sim, _, _ = prepare(edge)
        encoded.append(release.one(3 * release.COPIES + i, True, prepared=sim))
    if encoded[0] != encoded[1]:
        raise AssertionError(f"Clock packet mismatch at {i}")
    return encoded[0]


def replay(workers=6):
    raw = gzip.decompress(release.FILES[1].read_bytes())
    assert sha256(raw).hexdigest() == reader.PINS[1]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        comparison = b"".join(pool.map(match, range(release.COPIES), chunksize=8))
    # Derive the panel boundary independently of the size of the replay.
    offset = 0
    for _ in range(3 * release.COPIES):
        for row in reader.records(raw, offset):
            offset = row[-1]
    assert raw[offset:] == comparison
    return len(comparison), sha256(comparison).hexdigest()


if __name__ == "__main__":
    import sys

    for e in (NEAR, FAR, CONTACT):
        print(e, prepare(e)[1], sensitivity(e))
    if "--replay" in sys.argv:
        print(replay())
