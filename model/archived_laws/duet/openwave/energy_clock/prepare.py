"""Two antipodal strict contacts and two placements of the released halves on Duet L0."""

from collections import Counter
from functools import cache
from itertools import product
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
A = (0, 1)
B = (12, 13)
EDGES = {"A": A, "B": B}
PATHS = ((0, 4, 7, 17, 12), (1, 2, 9, 18, 13))
ACTIVE = frozenset(x for path in PATHS for x in path)


@cache
def graph():
    return law.graph()


def antipodes():
    _, d, _ = graph()
    dist = np.where(d @ d.T < 0, 1, 99)
    np.fill_diagonal(dist, 0)
    for k in range(20):
        dist = np.minimum(dist, dist[:, k, None] + dist[k, :])
    assert dist.max() == 5 and np.all((dist == 5).sum(axis=1) == 1)
    opposite = dist.argmax(axis=1)
    assert np.array_equal(dist[opposite][:, opposite], dist)
    assert tuple(opposite[list(A)]) == B[::-1] and dist[B] == 1
    assert np.all(dist[np.ix_(A, B)] == [[4, 5], [5, 4]])
    return opposite.tolist()


def word(i, j):
    yield "strict", *EDGES[i]
    yield "empty_reserve", *EDGES["B" if i == "A" else "A"]
    for path in PATHS:
        route = path if i == "A" else path[::-1]
        for a, b in zip(route, route[1:]):
            if i == j:
                yield "empty_reserve", b, a
            else:
                yield "transferred", a, b


def run(i, j, extra=None):
    if extra is not None and extra not in set(range(20)) - ACTIVE:
        raise ValueError("Place the extra half at an untouched home")
    vacancy, double = EDGES[i]
    target = EDGES[j]
    loads = np.ones(20, int)
    loads[vacancy], loads[double] = 0, 2
    sim = law.ExponentialRepair(loads, *graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    if extra is not None:
        sim.reserve2[extra] += 1
    sim.energy2 = sim.total()
    sim.check()
    rows = []
    questions = Counter()
    addresses = Counter()
    chance = 1.0
    for kind, a, b in word(i, j):
        pair = tuple(sorted((a, b)))
        strict = kind == "strict"
        op = event(sim, pair, int(a > b), "load" if strict else "reserve")
        key = (0, 0, 2, 2, 4, 4) if strict else (0, 0)
        row, answers = sim.compare(op, Branch(key))
        assert row["outcome"] == kind
        assert [r["answer"] for r in answers] == ["ready", "ready"] + (
            [3, 3, 4, 4] if strict else []
        )
        assert all(r["analyser"] == "native" for r in answers[4:])
        probability = prod(
            r["probabilities"][k] for r, k in zip(answers, key, strict=True)
        )
        chance *= probability * law.OFFER_WEIGHTS[0 if strict else 2] / 60
        addresses[pair] += 1
        questions.update(pair)
        rows.append([kind, a, b])
        assert np.all(sim.load == 1)
        assert max(abs(sim.cycles.T @ sim.electric)) == 1
        np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, rtol=0, atol=2e-12)
    assert chance > 0
    assert questions == Counter({h: 2 for h in ACTIVE})
    assert len(addresses) == 10 and max(addresses.values()) == 1
    prices = np.full(20, 6)
    prices[list(target)] += 1
    if extra is not None:
        prices[extra] += 1
    assert np.array_equal(sim.reserve2, prices)
    edge = event(sim, EDGES[i], 0).index
    assert np.flatnonzero(sim.electric).tolist() == [edge] and sim.electric[edge] == 1
    return (
        sim,
        dict(
            operations=rows,
            nonzero_edge=[vacancy, double, 1],
            face_sums=(sim.cycles.T @ sim.electric).tolist(),
            prices2=prices.tolist(),
            probability=float(chance),
        ),
        addresses,
    )


def prepare(i, j, extra=None):
    """Return the native simulator at the end of ten approved offers."""
    return run(i, j, extra)[0]


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cases = {}
    baseline = None
    for i, j in product("AB", repeat=2):
        _, data, addresses = run(i, j)
        if baseline is None:
            baseline = addresses
        assert addresses == baseline
        _, control, other = run(i, j, extra=5)
        assert other == baseline
        assert control["prices2"][5] == 7
        control["prices2"][5] -= 1
        assert control == data
        cases[i + j] = data
    return dict(
        antipodes=antipodes(),
        addresses_once_each=[list(p) for p in sorted(baseline)],
        questions_and_ticks=[2 * int(h in ACTIVE) for h in range(20)],
        extra_half_control=5,
        cases=cases,
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Preparation changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
