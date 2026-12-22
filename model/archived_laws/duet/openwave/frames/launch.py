"""Unsteered opposite signs from 0 and 13 through settlement."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from ..calorimeter import flight
from . import survey

SEED = 202612220402
N = 96
OUT = Path(__file__).with_name("launch.json.gz")
SECOND = Path(__file__).with_name("second.json.gz")
HOLDOUT = 48


def one(n):
    sign = 2 * (n % 2) - 1
    sim = survey.opening(0, sign)
    rng = np.random.default_rng([SEED, n])
    rows = []
    native = None
    while True:
        op = law.proposal(rng, sim)
        homes = sim.actors(op)
        result, answers = sim.compare(op, rng)
        mask = sum(
            int(a["answer"] == "ready") << k
            for k, a in enumerate(answers[: len(homes)])
        )
        row = [
            flight.KINDS.index(op.kind),
            int(op.index),
            int(op.choice),
            mask,
            flight.OUT.index(result["outcome"]),
        ]
        row.extend(int(a["answer"]) for a in answers[len(homes) :])
        rows.append(row)
        if result["outcome"] == "strict":
            assert native is None and np.all(sim.load == 1)
            assert [a["home"] for a in answers[-2:]] == list(homes)
            native = [round(float(a["probabilities"][4]), 12) for a in answers[-2:]]
        if native is not None and max(abs(sim.cycles.T @ sim.electric)) <= 2:
            break
        if len(rows) >= 100000:
            raise RuntimeError(f"Unfinished launch {n}")
    sim.check()
    sim.budget_check()
    _, adj, bound = flight.apparatus()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    # Delivery of the final local lists, counted separately from all clocks.
    bank = [1 << i for i in range(20)]
    for _ in range(bound):
        bank = [
            bank[i] | bank[a] | bank[b] | bank[c] for i, (a, b, c) in enumerate(adj)
        ]
    assert all(x == 2**20 - 1 for x in bank)
    return [sign, rows, native]


def generate(start=0, count=N):
    with ProcessPoolExecutor(max_workers=2) as pool:
        cases = list(pool.map(one, range(start, start + count)))
    return json.dumps(cases, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for target, start, count in ((OUT, 0, N), (SECOND, N, HOLDOUT)):
        data = generate(start, count)
        if sys.argv[1:] == ["--write"] and not target.exists():
            target.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(target.read_bytes()) == data
        print(target.name, sha256(data).hexdigest())
