"""Condition only the strict opening. Score every subsequent eight-question window."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from .joint_phase import ETA, follow, opening

RECEIPT = Path(__file__).with_suffix(".json")
N = 2048
LIMIT = 8


class BothReady:
    def __init__(self, rng):
        self.index = 0
        self.rng = rng

    def choice(self, size, p):
        self.index += 1
        if self.index <= 2:
            assert p[0] > 0
            return 0
        return self.rng.choice(size, p=p)


def trial(graph, s, rng):
    sim, strict = opening(graph, s, int(2 * rng.integers(2) - 1))
    while True:
        op = law.proposal(rng, sim)
        if {0, 1}.intersection(sim.actors(op)):
            break
        sim.compare(op, rng)
    row, _ = sim.compare(strict, BothReady(rng))
    assert row["outcome"] == "strict"
    rays = [law.basis(h)[:, 0] for h in (0, 1)]
    counts = [0, 0]
    hits = [None, None]
    while any(counts[h] < LIMIT and hits[h] is None for h in (0, 1)):
        op = law.proposal(rng, sim)
        actors = sim.actors(op)
        row, answers = sim.compare(op, rng)
        for h in (0, 1):
            if h in actors and hits[h] is None and counts[h] < LIMIT:
                counts[h] += 1
                rays[h], hits[h] = follow(sim, row, answers, h, rays[h])
    if None in hits or len({0, 1, hits[0][0], hits[1][0]}) != 4:
        return 0, 0, 0.0
    (_, x, a), (_, y, b) = hits
    return 1, int(np.sign(a * b) * x * y), float(s * ETA**2 * abs(a * b))


def arm(graph, s, seed):
    rng = np.random.default_rng(seed)
    rows = [trial(graph, s, rng) for _ in range(N)]
    routes, products, predictions = zip(*rows, strict=True)
    bins = [products.count(x) for x in (-1, 0, 1)]
    variance = bins[0] + bins[2] - sum(v * v for v in predictions)
    return dict(
        s=s,
        seed=seed,
        trials=N,
        routes=sum(routes),
        minus_zero_plus=bins,
        observed=sum(products) / N,
        predicted=sum(predictions) / N,
        conditional_standard_error=sqrt(variance) / N,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    return dict(
        limit=LIMIT, arms=[arm(graph, s, 202622081 + i) for i, s in enumerate((1, -1))]
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Joint phase sample changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
