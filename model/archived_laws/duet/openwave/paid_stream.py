"""Decode a common clock type from participating receivers' payment records."""

import gzip
import json
from pathlib import Path

import numpy as np

from .. import candidate as law

ARCHIVE = Path(__file__).with_suffix(".json.gz")
CASES = (("D", 3, 20261221201), ("T", 0, 20261221202))
LENGTH = 1024
THRESHOLD = 930


def draw(level, seed):
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2.fill(6)
    sim.reserve2[0] = 7
    sim.hands[:] = np.eye(5)[level]
    sim.energy2 = sim.total()
    sim.check()
    rng = np.random.default_rng(seed)
    ticks = [0] * 20
    questions = [0] * 20
    records = []
    while len(records) < LENGTH:
        op = law.proposal(rng, sim)
        actors = sim.actors(op)
        rec, replies = sim.compare(op, rng)
        for h, reply in zip(actors, replies, strict=True):
            questions[h] += 1
            ticks[h] += int(reply["answer"] == "ready")
        if op.kind != "reserve":
            continue
        a, b = op.choice, 1 - op.choice
        before = rec["before"]["reserve2"]
        if before[a] != 7 or replies[b]["answer"] != "ready":
            continue
        i, j = map(int, (actors[a], actors[b]))
        records.append(
            [
                i,
                questions[i],
                j,
                questions[j],
                ticks[j],
                int(before[a]),
                int(before[b]),
                int(rec["after"]["reserve2"][b]),
            ]
        )
    return records


def read(records):
    assert len(records) == LENGTH
    pairs = {tuple(sorted(map(int, p))) for p in law.graph()[0].pair}
    holder = 0
    questions = [0] * 20
    ticks = [0] * 20
    hits = 0
    for i, qi, j, qj, kj, donor, price, after in records:
        assert tuple(sorted((i, j))) in pairs and holder == i
        assert qi > questions[i] and qj > questions[j] and ticks[j] < kj <= qj
        assert donor == 7 and price == 6 and after in (6, 7)
        questions[i], questions[j], ticks[j] = qi, qj, kj
        if after == 7:
            holder = j
            hits += 1
    return dict(hits=hits, call="D" if hits >= THRESHOLD else "T")


def generate():
    return {name: draw(level, seed) for name, level, seed in CASES}


def verify(replay=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    packet = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    assert set(packet) == {case[0] for case in CASES}
    if replay:
        assert generate() == packet
    return {name: read(records) for name, records in packet.items()}


if __name__ == "__main__":
    import sys

    print(json.dumps(verify("--replay" in sys.argv), indent=2))
