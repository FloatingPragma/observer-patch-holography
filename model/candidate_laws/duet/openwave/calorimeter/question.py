"""Choose which bit to read only after all fourteen moves have completed."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
import sys
from pathlib import Path

import numpy as np

from . import flight

law = flight.law
WORDS = ("0022202", "0222200", "0020222", "2202020")
N = 2048
SEED = 202612220042
ARCHIVE = Path(__file__).with_suffix(".json.gz")


def stream(i, k):
    return np.random.default_rng([SEED, i, k])


def one(i, padded=False):
    message = int(stream(i, 0).integers(4))
    guide = stream(i, 1)
    load = np.ones(20, int)
    load[1], load[5] = 2, 0
    graph, adj, bound = flight.apparatus()
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[:3] = 7
    sim.energy2 = sim.total()

    def ask(op, rng, expected):
        record = []
        while True:
            r, answers = sim.compare(op, rng)
            row = [int(a["answer"] == "ready") for a in answers[:2]]
            row.extend(int(a["answer"]) for a in answers[2:])
            record.append(row)
            if r["outcome"] != "waiting":
                assert r["outcome"] == expected
                return record

    guide_log = []
    for partner in map(int, WORDS[message]):
        for a, b in ((1, partner), (partner, 1)):
            op = flight.loop.move(sim, a, b, 1)
            guide_log.append(ask(op, guide, "odd"))
            assert sim.load[b] == 2
    if padded:
        extra = stream(i, 4)
        for _ in range(6):
            for a, b in ((1, 0), (0, 1)):
                op = flight.loop.move(sim, a, b, 1)
                guide_log.append(ask(op, extra, "odd"))
                assert sim.load[b] == 2
    assert np.array_equal(sim.load, load) and not sim.electric.any()
    assert sim.reserve2.tolist() == [7] * 3 + [6] * 17
    which = int(stream(i, 2).integers(2))
    k = flight.loop.move(sim, 1, 5, 1).index
    op = law.Opportunity("load", k, which)
    assert sim.actors(op) == (1, 5) and sim.mesh.port[k] == 5
    response = ask(op, stream(i, 3), "strict")
    assert np.all(sim.load == 1)
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    return [message, guide_log, which, response]


def pad(i):
    return one(i, padded=True)


def generate(padded=False):
    with ProcessPoolExecutor(max_workers=2) as pool:
        runs = list(pool.map(pad if padded else one, range(N), chunksize=8))
    return json.dumps(runs, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    padded = "--padded" in sys.argv
    raw = generate(padded)
    if padded:
        ARCHIVE = ARCHIVE.with_name("padded.json.gz")
    if not ARCHIVE.exists():
        ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
