"""Reverse a three-edge source across the same measured contact."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .candidate import Race, duet
from .release import PAIR, launch

ARCHIVE = Path(__file__).with_name("star.gz")
COUNT = 256
SERVICES = 2048


def addresses(i):
    return (6, 0, 15, 16) if i % 2 else (0, 6, 1, 4)


def one(i):
    h, k, u, v = addresses(i)
    rng = np.random.default_rng([launch.SEED, 6, i])
    graph, adj, depth = launch.apparatus()
    sign = 1 - 2 * ((i // 2) % 2)
    s = np.ones(20, int)
    s[[h, v]] += sign
    s[[k, u]] -= sign
    sim = Race(s, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[h, u, v, k]] = [10, 12, 15, 16]
    sim.hands[:] = np.eye(5)[4]
    sim.hands[v] = np.eye(5)[0]
    sim.hands[k] = np.eye(5)[4 * ((i // 4) % 2)]
    sim.energy2 = sim.total()
    sim.check()
    posted = [0] * 30
    first = []
    for a, b, target in ((h, u, "strict"), (v, h, "odd"), (h, k, "strict")):
        op = launch.loop.move(sim, a, b, sign)
        while True:
            rec, ans = sim.compare(op, rng)
            posted[op.index] = rec["after"]["electric"][0]
            first.append([rec, [entry["answer"] for entry in ans]])
            if rec["outcome"] != "waiting":
                assert rec["outcome"] == target
                break
    assert np.all(sim.load == 1) and posted == sim.electric.tolist()
    assert sum(e * e for e in posted) == 3 and max(abs(sim.cycles.T @ sim.electric)) == 2
    assert duet.sphere._consent(sim.load, np.array(adj).T, depth) == 0
    sim.publish(posted)
    edge = sim.mesh.pair.tolist().index(PAIR)
    later = []
    for _ in range(SERVICES):
        for rec, ans in sim.service(edge, rng):
            mask = sum((x["answer"] == "ready") << j for j, x in enumerate(ans))
            later.append(
                [rec["choice"], mask, *rec["before"]["reserve2"], *rec["after"]["reserve2"]]
            )
            if len(later) > 50000:
                raise RuntimeError(i)
    sim.publish(posted)
    sim.check()
    sim.budget_check()
    return first, later


def generate(workers):
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        trials = list(pool.map(one, range(COUNT)))
    raw = json.dumps(trials, separators=(",", ":"), allow_nan=False).encode()
    if not ARCHIVE.exists():
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest(), sum(len(rows) for _, rows in trials))


if __name__ == "__main__":
    generate(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
