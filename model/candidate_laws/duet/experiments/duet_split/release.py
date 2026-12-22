"""Booked launches. Every question goes through the full comparison."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np

from model.candidate_laws.duet.openwave import loop
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import event
from .candidate import Split, duet

ARCHIVE = Path(__file__).with_name("releases.gz")
SEED = 202612218
DELAYS = (0, 24, 49, 74, 99)
REPEATS = (1024, 1024, 64, 64)
PROBES = 12
EXTRA = Path(__file__).with_name("offset.gz")
OFFSET = 11
OTHER = Path(__file__).with_name("other.gz")
TIMES = (7, 36, 68)
PER_DELAY = 640


class Route(NamedTuple):
    holder: int
    collector: int
    clock_peer: int
    target: int
    meter: int


OUT = Route(6, 4, 3, 15, 16)
OTHER_ROUTE = Route(4, 6, 16, 7, 3)


def other_keys():
    return ((4, i) for i in range(len(TIMES) * PER_DELAY))


def extra_keys():
    return ((0, i) for i in range(10000, 10512))


def keys():
    for arm, n in enumerate(REPEATS):
        for i in range(len(DELAYS) * n):
            yield arm, i


def opening(key, model=Split):
    arm, i = key
    sign = 1 - 2 * (i % 2)
    graph, adj, bound = apparatus()
    loads = np.ones(20, int)
    loads[:2] = 1 + sign, 1 - sign
    if arm == 3:
        sim = duet.ExponentialRepair(loads, *graph)
    else:
        sim = model(loads, *graph, pay=arm != 2)
    sim.reserve2[:] = 6
    route = OTHER_ROUTE if arm == 4 else OUT
    sim.reserve2[[0, route.holder, route.target]] = (10, 8, 8 if arm == 0 else 7)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.hands[route.collector] = np.eye(5)[4 * ((i // 2) % 2)]
    sim.energy2 = sim.total()
    sim.check()
    return sim, sign, adj, bound


def settle(key, delay=None, model=Split):
    arm, i = key
    rng = np.random.default_rng([SEED, arm, i])
    sim, sign, adj, bound = opening(key, model)
    rows = []

    def ask(op):
        record, readings = sim.compare(op, rng)
        mask = sum((a["answer"] == "ready") << j for j, a in enumerate(readings[:2]))
        row = [op.kind, op.index, op.choice, mask, record["outcome"]]
        if op.kind == "load":
            row.extend([record["before"], record["after"], [a["answer"] for a in readings[2:]]])
        rows.append(row)
        if len(rows) > 10000:
            raise RuntimeError(f"unfinished launch {key}")
        return record["outcome"], mask

    def booked(op, expected):
        while True:
            result, _ = ask(op)
            if result != "waiting":
                assert result == expected
                return

    def request(sender, receiver):
        return event(sim, sorted((sender, receiver)), int(sender > receiver), "reserve")

    def collect(sender, receiver):
        pay = request(sender, receiver)
        while ask(pay)[0] != "empty_reserve":
            pass

    h, first, helper, target, second = OTHER_ROUTE if arm == 4 else OUT
    booked(loop.move(sim, 0, h, sign), "odd")
    collect(0, first)
    probe = request(helper, first)
    for _ in range(PROBES):
        ask(probe)
    empty = request(second, h)
    ticks = DELAYS[i // REPEATS[arm]] if delay is None else delay
    while ticks:
        ticks -= (ask(empty)[1] >> (1 - empty.choice)) & 1
    result, _ = ask(loop.move(sim, h, target, sign))
    if result == "odd":
        collect(h, second)
        booked(loop.move(sim, target, h, sign), "odd")
    booked(loop.move(sim, h, 0, sign), "odd")
    booked(event(sim, [0, 1], 0), "strict")
    sim.budget_check()
    assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) == 1
    assert duet.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    bank = [1 << h for h in range(20)]
    for _ in range(bound):
        bank = [m | bank[a] | bank[b] | bank[c] for m, (a, b, c) in zip(bank, adj, strict=True)]
    assert all(m == (1 << 20) - 1 for m in bank)
    return sim, rows


def one(key, delay=None):
    return settle(key, delay)[1]


def offset(key):
    return one(key, delay=OFFSET)


def other(key):
    return one(key, delay=TIMES[key[1] // PER_DELAY])


def generate(workers, panel="main"):
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    path, run, sample = {
        "main": (ARCHIVE, one, keys),
        "--offset": (EXTRA, offset, extra_keys),
        "--other": (OTHER, other, other_keys),
    }[panel]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(run, sample(), chunksize=8))
    raw = json.dumps(rows, separators=(",", ":"), allow_nan=False).encode()
    if not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(rows), sha256(raw).hexdigest())


if __name__ == "__main__":
    generate(
        int(sys.argv[1]) if len(sys.argv) > 1 else 3, sys.argv[2] if len(sys.argv) > 2 else "main"
    )
