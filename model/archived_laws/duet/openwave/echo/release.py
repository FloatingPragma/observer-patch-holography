"""Generate and replay journal packets for two returns to 0 on ordinary Duet."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from math import exp
from pathlib import Path

import numpy as np

from ... import candidate as law

SEED = 2026122117
OUT = ((0, 1, 2, 9, 18, 13), (0, 6, 16, 11, 12, 13))
PATHS = tuple(route + route[-2::-1] for route in OUT)
KEEP = 0.6
N = 128
KINDS = ("load", "face", "reserve")


def keys():
    return product((1, 6), (1, 6), range(N))


def encode(obj):
    return json.dumps(obj, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()


@cache
def layout():
    mesh, d, cycles = law.graph()
    contacts = [tuple(map(int, pair)) for pair in mesh.pair]
    adj = [sorted(y for edge in contacts if x in edge for y in edge if y != x) for x in range(20)]
    depth = int(law.sphere._flood(adj)["latest_seal_version"])
    return (mesh, d, cycles), contacts, adj, depth


def trial(key):
    writer, pressure, _ = key
    graph, pairs, adj, depth = layout()
    rng = np.random.default_rng([SEED, *key])
    coins = [np.random.default_rng([SEED, *key, h + 1]) for h in range(20)]
    loads = np.ones(20, int)
    loads[0], loads[writer] = 2, 0
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[0 if writer == pressure else pressure] += 12
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.check()
    packets = []
    versions = [0] * 20

    def compare(op, analyser=None, *, free=False):
        homes = sim.actors(op)
        record, readings = sim.compare(op, rng, analyser_override=analyser)
        mask = kept = 0
        for slot, h in enumerate(homes):
            versions[h] += 1
            reply = readings[slot]
            assert reply["home"] == h and reply["kind"] == "readiness"
            if reply["answer"] == "ready":
                mask |= 1 << slot
                if free:
                    q = record["before"]["reserve2"][slot] / 2
                    r = exp((law.GAMMA - q) / 16)
                    assert KEEP <= r <= 1
                    if coins[h].random() < KEEP / r:
                        kept |= 1 << slot
        row = [
            KINDS.index(op.kind),
            op.index,
            op.choice,
            mask,
            kept,
            record["outcome"],
            record["before"],
            record["after"],
            [int(a["answer"]) for a in readings[len(homes) :]],
        ]
        packets.append(row)
        return record["outcome"], kept

    edge = pairs.index((0, writer))
    energy = {h: np.eye(5) for h in (0, writer)}
    for kind, choice, target, analyser in (
        ("load", 0, "strict", energy),
        ("reserve", 1, "transferred", None),
    ):
        booked = law.Opportunity(kind, edge, choice)
        while True:
            status, _ = compare(booked, analyser)
            if status == target:
                break
            assert status == "waiting"
    assert np.all(sim.load == 1) and np.max(abs(graph[2].T @ sim.electric)) == 1
    assert sim.reserve2[0] == 8 and sim.reserve2[pressure] == 18
    start = len(packets)
    stops = [0, 0]
    while min(stops) < 10:
        op = law.proposal(rng, sim)
        status, kept = compare(op, free=True)
        if op.kind == "load" and kept == 3:
            assert status == "quiet"
            for j, k in enumerate(stops):
                if k < 10 and pairs[op.index] == tuple(sorted(PATHS[j][k : k + 2])):
                    stops[j] += 1
        if len(packets) - start >= 100000:
            raise RuntimeError(f"Unfinished release {key}")
    sim.check()
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, depth) == 0
    # Deliver the completed tapes by previous-version union of neighbours' tapes.
    bank = [1 << i for i in range(20)]
    for _ in range(depth):
        bank = [
            mask | bank[a] | bank[b] | bank[c] for mask, (a, b, c) in zip(bank, adj, strict=True)
        ]
    assert all(mask == (1 << 20) - 1 for mask in bank)
    return encode(
        dict(key=list(key), start=start, versions=versions, delivery=depth, packets=packets)
    )


def save(item):
    key, folder = item
    raw = trial(key)
    filename = "%d-%d-%03d.json.gz" % key
    path = folder / filename
    if path.exists():
        if gzip.decompress(path.read_bytes()) != raw:
            raise ValueError(f"Changed replay {key}")
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=5, mtime=0))
    return filename, sha256(raw).hexdigest()


def generate(folder, workers):
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    folder.mkdir(exist_ok=True, parents=True)
    records = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (filename, digest) in enumerate(
            pool.map(save, ((key, folder) for key in keys())), 1
        ):
            records[filename] = digest
            if i % 32 == 0:
                print(i, filename, flush=True)
    manifest = encode(
        dict(seed=SEED, source="a63641aefa90562dbaaea93b695d531c50bf2857", runs=records)
    )
    path = folder / "manifest.json"
    if path.exists():
        assert path.read_bytes() == manifest
    else:
        path.write_bytes(manifest)
    print(sha256(manifest).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    generate(args.folder, args.workers)
