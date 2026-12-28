"""Acquire the two paid turns and two work witnesses on the native Level 202 chart."""

import argparse
import gzip
import json
import sys
from dataclasses import replace
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "particle_identification/energy/recoil"))
import sphere


TRUNK = (
    32670726,
    32670723,
    32670744,
    32670733,
    33358354,
    33358359,
    33358356,
    33358451,
    33358460,
    33358437,
    33358346,
    33358363,
    33358366,
    33358361,
)
SOURCES = ((32670748, 32670725), (32676866, 32670725), (33358336, 32670721))
ARMS = (
    (33358361, 33358338, 33363973, 33363996),
    (33358361, 33358348, 33363987, 33363996),
)
FORKS = (33358361, 33363999)
TASKS = (33363992, 33363994)
WITNESSES = (33363981, 33363989)
CLOSERS = (33360914, 33364082)
STOPS = (33363982, 33363990)
PAYERS = ((32677318, 32676932), (33360928, 33360932))
DRAINS = (32677315, 33360935)


def opening(width, reverse, tagged, reporters=()):
    # Both forks initially face the first arm. Only a real issue can change that.
    edges = {}

    def aim(u, v):
        assert edges.setdefault(u, v) == v

    for source in SOURCES:
        path = (*source, *TRUNK)
        for u, v in zip(path, path[1:]):
            aim(u, v)
    for branch in ARMS:
        for u, v in zip(branch[1:], branch[2:]):
            aim(u, v)
    aim(FORKS[0], ARMS[0][1])
    aim(ARMS[0][-1], FORKS[1])
    aim(FORKS[1], TASKS[0])
    for u, v, closer, stop in zip(TASKS, WITNESSES, CLOSERS, STOPS):
        aim(u, v)
        aim(closer, v)
        aim(v, stop)
    for pair, outlet in zip(PAYERS, DRAINS):
        for u in pair:
            aim(u, outlet)
    cover = set(edges) | set(edges.values()) | set(reporters)
    for _ in range(width):
        cover |= {v for u in cover for v in sphere.chart(u)}
    bare = sphere.native_map(cover)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(bare.names) for lane in (0, 1)
    }
    stock, hand, mask = np.zeros_like(bare.stock), bare.hand.copy(), bare.mask.copy()
    vacant = {ARMS[0][1], TASKS[0], *WITNESSES}
    assert not set(reporters).intersection(vacant)
    for u in reporters:
        stock[ids[u]] = 1
    for u, v in edges.items():
        assert not sphere.drain(u // 2)
        k = sphere.chart(u).index(v)
        stock[ids[u]] = int(u not in vacant)
        hand[ids[u]] = k
        assert bare.near[ids[u], k] == (bare.sink if v in DRAINS else ids[v])
    for fork, alternative in zip(FORKS, (ARMS[1][1], TASKS[1])):
        assert sphere.chart(fork)[(hand[ids[fork]] + 1) % 3] == alternative
    for source, _ in SOURCES:
        if tagged:
            mask[ids[source]] = 1
    priority = np.sort(bare.near, axis=1)
    priority[priority == bare.sink] = -1
    if reverse:
        priority = bare.priority
    mesh = replace(bare, stock=stock, hand=hand, mask=mask, priority=priority)
    return sphere.Settlement(mesh).advance(), ids


def stage(base, ids, grants, roster):
    local = [ids[u] for u in grants]
    bank = sphere.reserve(base, local)
    sphere.advance_reserved(bank, local)
    starts = base.credit + base.debit
    changed = np.flatnonzero(bank.credit + bank.debit != starts)
    records = {}
    for i in changed:
        u = 2 * bank.a.names[i // 2] + int(i % 2)
        doors = sphere.chart(u)
        inputs = [
            2 * bank.a.names[j // 2] + int(j % 2) for j in bank.a.priority[i] if j >= 0
        ]
        assert set(inputs) == {v for v in doors if not sphere.drain(v // 2)}, (
            u,
            doors,
            inputs,
        )
        assert roster.setdefault(str(u), [list(doors), inputs]) == [list(doors), inputs]
        records[str(u)] = bank.words(i)[int(starts[i]) :].tobytes().hex()
    assert bank.settled
    return bank, records


def acquire(width, reporters=()):
    rosters = [{}, {}]
    exposures = []
    for priority, tagged in product((0, 1), repeat=2):
        bank, ids = opening(width, priority, tagged, reporters)
        roster = rosters[priority]
        for a, b, x, y in product((0, 1), repeat=4):
            grants = (
                FORKS[0] if a else ARMS[0][1],
                FORKS[1] if b else TASKS[0],
                PAYERS[0][x],
                PAYERS[1][y],
            )
            ready, setup = stage(bank, ids, grants, roster)
            assert max(ready.stock[:-1]) == 1
            modes = [(str(u), [u]) for u, _ in SOURCES]
            if not tagged:
                modes += [
                    ("blank", []),
                    ("standard", [FORKS[0]]),
                    ("task0", [TASKS[0]]),
                    ("task1", [TASKS[1]]),
                ]
            for mode, release in modes:
                after, science = stage(ready, ids, release, roster)
                closed, closing = stage(after, ids, CLOSERS, roster)
                row = dict(
                    priority=priority,
                    tagged=tagged,
                    turns=[a, b],
                    bystanders=[x, y],
                    mode=mode,
                    setup=setup,
                    science=science,
                    closing=closing,
                )
                if reporters:
                    assert all(closed.stock[ids[u]] == 1 for u in reporters)
                    _, row["probe"] = stage(closed, ids, reporters, roster)
                exposures.append(row)
    return dict(rosters=rosters, exposures=exposures)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for verification.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if args.record and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(f"{len(data['exposures'])} exposures agree on both collars.")
