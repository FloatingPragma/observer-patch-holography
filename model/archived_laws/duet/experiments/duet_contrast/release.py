"""Duet Contrast on all L0 launch sites. Write every comparison and both publications."""

from collections import deque
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from .candidate import Contrast, duet

ARCHIVE = Path(__file__).with_name("releases.gz")
SEED = 2026122119
KINDS = ("load", "face", "reserve")
OUT = ("waiting", "quiet", "strict", "stable", "transferred", "both_ready", "empty_reserve")


@cache
def layout():
    graph = duet.graph()
    return graph, [tuple(map(int, e)) for e in graph[0].pair]


def keys():
    yield from product(range(2), range(2), range(20))
    yield from product(range(2), (2, 3), (2, 9))


def path(neighbours, start, end):
    pending = deque([[start]])
    seen = {start}
    while pending:
        chain = pending.popleft()
        if chain[-1] == end:
            return chain
        for h in sorted(neighbours[chain[-1]]):
            if h not in seen:
                pending.append(chain + [h])
                seen.add(h)
    raise ValueError("Disconnected")


def one(key):
    gate, arm, h = key
    graph, pairs = layout()
    rng = np.random.default_rng([SEED, *key])
    loads = np.ones(20, int)
    if arm != 2:
        loads[:2] = (0, 2) if arm == 1 else (2, 0)
    sim = Contrast(loads, graph, pay_waiting=bool(gate), memory=arm != 3)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    if arm == 2:
        sim.reserve2[:2] = 7
    sim.energy2 = sim.total()
    sim.check()
    posted = [0] * 30
    rows = []

    def ask(op, analyser=None):
        homes = sim.actors(op)
        row, ans = sim.compare(op, rng, analyser_override=analyser)
        mask = sum(int(r["answer"] == "ready") << slot for slot, r in enumerate(ans[: len(homes)]))
        if op.kind == "load":
            posted[op.index] = row["after"]["electric"][0]
        if len(rows) >= 200000:
            raise RuntimeError(key)
        rows.append(
            [
                KINDS.index(op.kind),
                op.index,
                op.choice,
                mask,
                OUT.index(row["outcome"]),
                row["before"]["reserve2"],
                row["after"]["reserve2"],
            ]
            + (
                [*row["after"]["electric"], *(int(a["answer"]) for a in ans[2:])]
                if op.kind == "load"
                else []
            )
        )
        return row["outcome"]

    if arm != 2:
        op = duet.Opportunity("load", pairs.index((0, 1)), 0)
        while ask(op, {0: np.eye(5), 1: np.eye(5)}) == "waiting":
            pass
        assert rows[-1][4] == OUT.index("strict")
    for start in range(2):
        route = path(sim.neighbours, start, h)
        for a, b in zip(route, route[1:]):
            op = duet.Opportunity("reserve", pairs.index(tuple(sorted((a, b)))), int(a > b))
            while ask(op) != "transferred":
                pass
    assert sim.reserve2[h] == 8 and np.all(sim.load == 1)
    assert np.max(abs(graph[2].T @ sim.electric)) <= 1
    assert duet.sphere._consent(sim.load, np.array(sim.neighbours).T, sim.rounds) == 0
    sim.publish(posted)
    cut = len(rows)
    while ask(duet.proposal(rng, sim)) != "transferred":
        pass
    assert np.array_equal(posted, sim.electric)
    sim.check()
    sim.publish(posted)
    return [cut, rows]


def run(workers=10):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        trials = []
        for i, records in enumerate(pool.map(one, keys()), 1):
            trials.append(records)
            if i % 10 == 0:
                print(i, flush=True)
    raw = json.dumps(trials, separators=(",", ":")).encode()
    if not ARCHIVE.exists():
        ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__" and "--generate" in sys.argv:
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    run()
