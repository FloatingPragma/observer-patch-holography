"""An unrestricted response at 7 after a disjoint source has disappeared."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
import sys
import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.openwave.writer import paths

HERE = Path(__file__).parent
ARCHIVE = HERE / "free.json.gz"
SEED = 202612220010
RUNS = 96


@cache
def setup():
    graph = law.graph()
    adj = paths.graph()
    bound = int(law.sphere._flood(adj)["latest_seal_version"])
    return graph, adj, bound


def opening(s, t):
    graph, _, _ = setup()
    load = np.ones(20, int)
    load[2] += s
    load[0] -= s
    load[8] += t
    sim = law.ExponentialRepair(load, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[2, 1, 3, 4, 7]] = 7
    sim.reserve2[8] = 9
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    return sim


def one(key):
    s, t, i = key
    rng = np.random.default_rng([SEED, s + 1, t + 1, i])
    _, adj, bound = setup()
    sim = opening(s, t)
    target = move(sim, 7, 17, t)
    bank = [set() for _ in range(20)]
    versions = [0] * 20
    ticks = [0] * 20
    records = []

    def ask(op, stage):
        homes = list(sim.actors(op))
        rec, replies = sim.compare(op, rng)
        mask = 0
        for k, h in enumerate(homes):
            r = replies[k]
            assert r["home"] == h and r["kind"] == "readiness"
            versions[h] += 1
            ready = int(r["answer"] == "ready")
            mask |= ready << k
            ticks[h] += ready
            bank[h].add(len(records))
        records.append(
            [
                stage,
                op.kind,
                op.index,
                op.choice,
                homes,
                [versions[h] for h in homes],
                [ticks[h] for h in homes],
                mask,
                rec["before"]["reserve2"],
                rec["after"]["reserve2"],
                [r["answer"] for r in replies[len(homes) :]],
                rec["outcome"],
            ]
        )
        return rec["outcome"], rec["before"]["load"] != rec["after"]["load"]

    def complete(op, stage):
        while True:
            answer, _ = ask(op, stage)
            if answer != "waiting":
                return answer

    if s:
        assert complete(move(sim, 2, 1, s), "prepare") == "odd"
        assert complete(move(sim, 1, 0, s), "prepare") == "strict"
    assert complete(law.Opportunity("face", 0, 0), "prepare") == "stable"
    assert np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    for a, b in pairwise((8, 3, 4, 7)):
        assert complete(move(sim, a, b, t), "carry") == "odd"
    assert sim.load[7] == 1 + t and sim.reserve2[7] == sim.reserve2[17] == 6
    assert np.count_nonzero(sim.load != 1) == 1
    heard = False
    while True:
        op = law.proposal(rng, sim)
        outcome, moved = ask(op, "free")
        if moved:
            break
        if heard and op == target and outcome != "waiting":
            assert outcome == "insufficient_reserve"
            break
        if op.kind == "face" and op.index == 10 and outcome != "waiting":
            heard = True
    while True:
        paid = False
        for j in range(12):
            paid |= complete(law.Opportunity("face", j, 0), "finish") == "released"
        if not paid:
            break
    sim.budget_check()
    assert int(law.sphere._consent(sim.load, np.array(adj).T, bound)) == (
        2 if t == 1 else 1
    )
    for _ in range(bound):
        bank = [c.union(*(bank[j] for j in adj[h])) for h, c in enumerate(bank)]
    assert all(len(c) == len(records) for c in bank)
    return json.dumps(
        records, separators=(",", ":"), default=lambda x: x.item()
    ).encode()


def keys():
    return product((1, -1, 0), (1, -1), range(RUNS))


def generate():
    with ProcessPoolExecutor(max_workers=2) as pool:
        return b"[" + b",".join(pool.map(one, keys(), chunksize=4)) + b"]"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    if "--generate" in sys.argv:
        raw = generate()
        if not ARCHIVE.exists():
            ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
        print(sha256(raw).hexdigest())
