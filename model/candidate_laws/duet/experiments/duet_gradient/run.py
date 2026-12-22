"""Complete free proposals, inserted clock questions and final publication."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .candidate import Gradient, duet
from ...openwave.calorimeter.flight import KINDS, OUT
from ..duet_cycle.run import publish, seal

SEED = [20261222, 235]
SPARE = ((1, 3), (1, 2), (1, 1), (2, 1))
ARCHIVE = Path(__file__).with_name("records.gz")
SUITES = ("zero", "one", "two", "three", "ordinary", "free", "reserve", "calibration")


@cache
def layout():
    return duet.graph()


def opening(arm, trial):
    loads = np.ones(20, int)
    sign = 1 - 2 * (trial % 2)
    extra = np.zeros(20, int)
    if arm == "calibration":
        extra[10] = 1
    elif arm == "reserve":
        extra[0] = 1
    else:
        loads[0], loads[4] = 1 + sign, 1 - sign
        idx = (
            (trial // 2) % 4
            if arm == "free"
            else 2 if arm == "ordinary" else SUITES.index(arm)
        )
        extra[0], extra[6] = SPARE[idx]
    law = duet.ExponentialRepair if arm == "ordinary" else Gradient
    sim = law(loads, *layout())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6 + extra
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    return sim


def clicks(sim, op, n, rng):
    bits = bytearray()
    for _ in range(n):
        row, answers = sim.compare(op, rng)
        assert row["outcome"] in ("waiting", "empty_reserve")
        bits.append(
            (answers[0]["answer"] == "ready") + 2 * (answers[1]["answer"] == "ready")
        )
    return bits.hex()


def sample(job):
    arm, trial = job
    sim = opening(arm, trial)
    rng, meter = [
        np.random.default_rng([*SEED, SUITES.index(arm), trial, k]) for k in range(2)
    ]
    pages = [[] for _ in range(20)]
    order = []
    references = [[] for _ in range(20)]
    clearing = False

    def store(homes, record):
        owner = homes[0]
        if arm == "free":
            # Every participant records the owner's local question number.
            ref = [owner, len(pages[owner]), int(clearing)]
            for h in homes:
                references[h].append(ref)
        order.append(owner)
        pages[owner].append(record)

    def ask(op):
        row, ans = sim.compare(op, rng)
        homes = sim.actors(op)
        mask = sum(
            (a["answer"] == "ready") << j for j, a in enumerate(ans[: len(homes)])
        )
        store(
            homes,
            [
                KINDS.index(op.kind),
                int(op.index),
                int(op.choice),
                mask,
                OUT.index(row["outcome"]),
                *[int(a["answer"]) for a in ans[len(homes) :]],
            ],
        )
        return row

    def through(op):
        while ask(op)["outcome"] == "waiting":
            pass

    def probe(edge, choice, n):
        op = duet.Opportunity("reserve", edge, choice)
        store(sim.actors(op), [3, edge, choice, clicks(sim, op, n, meter)])

    def observe():
        through(duet.Opportunity("face", 5, 0))
        probe(21, 0, 2048)
        through(duet.Opportunity("face", 9, 0))
        probe(17, 1, 8192)

    if arm == "calibration":
        probe(17, 1, 4096)
    elif arm == "reserve":
        through(duet.Opportunity("reserve", 22, 0))
        observe()
    else:
        eligible = arm != "free"
        while True:
            op = duet.proposal(rng, sim)
            row = ask(op)
            if row["outcome"] == "strict":
                break
            if row["before"] != row["after"]:
                if eligible and op.kind == "load" and op.index == 22:
                    assert row["after"]["load"][0] == 1
                    observe()
                eligible = False

    seal(sim)
    boundary = len(order)
    clearing = True
    if arm != "ordinary":
        while True:
            start = sim.work.copy()
            for i in range(12):
                through(duet.Opportunity("face", i, 0))
            if np.array_equal(start, sim.work):
                break
        assert np.max(abs(sim.cycles.T @ sim.work)) <= 2
    sim.budget_check()
    seal(sim)
    copies = publish([json.dumps(p, separators=(",", ":")).encode() for p in pages])
    result = [
        arm,
        trial,
        boundary,
        bytes(order).hex(),
        [json.loads(copies[h]) for h in range(20)],
    ]
    if arm == "free":
        from .free import history

        delivered = publish([json.dumps(p).encode() for p in references])
        decoded, _, _ = history(result)
        if decoded != [json.loads(delivered[h]) for h in range(20)]:
            raise ValueError("Compressed replay lost local references")
    return result


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    jobs = [
        (a, i)
        for i in range(256)
        for a in SUITES
        if i < 64 or a not in ("calibration", "reserve")
    ]
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(list(pool.map(sample, jobs)), separators=(",", ":")).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != out:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(out, mtime=0))
    print(len(out), sha256(out).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
