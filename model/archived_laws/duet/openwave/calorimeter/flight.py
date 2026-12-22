"""Hold the two visit counts fixed. Let all later offers run through cancellation."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop
from model.candidate_laws.duet.openwave.writer import paths

ARCHIVE = Path(__file__).with_suffix(".json.gz")
SEED = 202612220038
N = 192
WORDS = ((0, 0, 2, 2, 2), (2, 2, 2, 0, 0))
KINDS = ("load", "face", "reserve")
OUT = (
    "waiting",
    "quiet",
    "insufficient_reserve",
    "odd",
    "strict",
    "empty_reserve",
    "transferred",
    "stable",
    "released",
)


@cache
def apparatus():
    graph = law.graph()
    adj = paths.graph()
    return graph, adj, int(law.sphere._flood(adj)["latest_seal_version"])


def one(i, *, seed=SEED, itineraries=WORDS, source=1, receiver=5):
    """Both releases use a common three-half apparatus and the native offer law."""
    partners = sorted(set(itineraries[0]))
    assert source < receiver and len(partners) == 2
    assert all(sorted(w) == sorted(itineraries[0]) for w in itineraries)
    stocks = [source, *partners]
    streams = [np.random.default_rng([seed, i, k]) for k in range(3)]
    coin = int(streams[0].integers(len(itineraries)))
    graph, adj, bound = apparatus()
    load = np.ones(20, int)
    load[source], load[receiver] = 2, 0
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[stocks] = 7
    sim.energy2 = sim.total()
    bank = [1 << k for k in range(20)]

    def ask(op, stream, rows):
        homes = sim.actors(op)
        rec, reply = sim.compare(op, stream)
        mask = sum(
            int(a["answer"] == "ready") << j for j, a in enumerate(reply[: len(homes)])
        )
        row = [
            KINDS.index(op.kind),
            int(op.index),
            int(op.choice),
            mask,
            OUT.index(rec["outcome"]),
        ]
        row.extend(int(a["answer"]) for a in reply[len(homes) :])
        rows.append(row)
        return rec, reply

    guided = []
    for n in itineraries[coin]:
        for a, b in ((source, n), (n, source)):
            while True:
                r, _ = ask(loop.move(sim, a, b, 1), streams[1], guided)
                if r["outcome"] != "waiting":
                    break
            assert r["outcome"] == "odd" and sim.load[b] == 2
    assert np.array_equal(sim.load, load) and not sim.electric.any()
    assert sim.reserve2.tolist() == [6 + int(k in stocks) for k in range(20)]
    rows = []
    while True:
        op = law.proposal(streams[2], sim)
        r, ans = ask(op, streams[2], rows)
        if r["outcome"] == "strict":
            assert (
                sim.actors(op) == (source, receiver)
                and ans[5]["home"] == receiver
                and ans[5]["kind"] == "phase"
            )
            audit = round(float(ans[5]["probabilities"][4]), 12)
            break
        assert len(rows) < 1_000_000
    assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) <= 2
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    for _ in range(bound):
        bank = [
            m | bank[a] | bank[b] | bank[c]
            for m, (a, b, c) in zip(bank, adj, strict=True)
        ]
    assert all(m == (1 << 20) - 1 for m in bank)
    return [coin, guided, rows, audit]


def generate(trial=one, count=N):
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(trial, range(count), chunksize=4))
    return json.dumps(rows, separators=(",", ":")).encode()


def regenerate(archive=ARCHIVE, trial=one, count=N):
    if not __debug__:
        raise RuntimeError("Use assertions")
    if "--generate" in sys.argv:
        raw = generate(trial, count)
        if not archive.exists():
            archive.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
        print(sha256(raw).hexdigest())


if __name__ == "__main__":
    regenerate()
