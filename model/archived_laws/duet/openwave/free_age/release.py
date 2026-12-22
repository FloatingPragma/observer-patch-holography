"""Free ground launches until cancellation, then read each endpoint once more."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import flight
from model.candidate_laws.duet.openwave import loop

SEED = 202612220057
N = 6144
PATH = Path(__file__).with_suffix(".json.gz")


def one(i, seed=SEED, opposite=1, guided=False):
    stream = np.random.default_rng([seed, i, 1] if guided else [seed, i])
    load = np.ones(20, int)
    sign = 1 - 2 * (i % 2)
    load[0], load[opposite] = 1 + sign, 1 - sign
    graph, adj, bound = flight.apparatus()
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.reserve2[:] = 6
    sim.reserve2[[0, 5 - opposite, 6]] = 7
    sim.energy2 = sim.total()
    rows, after = [], []
    pending = {0, opposite}
    if guided:
        assert opposite == 1
        apparatus = np.random.default_rng([seed, i, 0])
        delay = int(apparatus.integers(20, 101))
        setting = int(apparatus.integers(2))
        legs = 0
    done = False
    while pending:
        if not guided or done:
            op = law.proposal(stream, sim)
        elif legs == 3 and delay:
            op = law.Opportunity("face", 10, 0)
            delay -= 1
        elif legs < 6:
            a = 4 * (legs % 2)
            op = loop.move(sim, a, 4 - a, sign)
        else:
            op = law.Opportunity("load", loop.move(sim, 0, 1, sign).index, setting)
        homes = sim.actors(op)
        rec, ans = sim.compare(op, stream)
        mask = sum(
            int(item["answer"] == "ready") << j
            for j, item in enumerate(ans[: len(homes)])
        )
        row = [
            flight.KINDS.index(op.kind),
            int(op.index),
            int(op.choice),
            mask,
            flight.OUT.index(rec["outcome"]),
            rec["before"]["reserve2"],
            rec["after"]["reserve2"],
        ]
        row.extend(int(item["answer"]) for item in ans[len(homes) :])
        if done:
            after.append(row)
            pending.difference_update(homes)
        else:
            rows.append(row)
            if guided and op.kind == "load" and rec["outcome"] != "waiting":
                if legs < 6:
                    assert rec["outcome"] == "odd" and len(ans) == 4
                    legs += 1
                else:
                    assert rec["outcome"] == "strict"

            if rec["outcome"] == "strict":
                assert (
                    homes == (0, opposite)
                    and ans[-1]["home"] == opposite
                    and ans[-1]["kind"] == "phase"
                )
                assert max(abs(sim.cycles.T @ sim.electric)) <= 2
                done = True
        assert len(rows) + len(after) < 1000000
    assert np.all(sim.load == 1)
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    bank = [1 << k for k in range(20)]
    for _ in range(bound):
        bank = [
            m | bank[a] | bank[b] | bank[c]
            for m, (a, b, c) in zip(bank, adj, strict=True)
        ]
    assert all(m == (1 << 20) - 1 for m in bank)
    return [sign, rows, after]


def generate(trial=one, count=N):
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(trial, range(count), chunksize=4))
    return json.dumps(rows, separators=(",", ":")).encode()


def check(path=PATH, trial=one, count=N):
    if not __debug__:
        raise RuntimeError("Use assertions")
    raw = generate(trial, count)
    if not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    check()
