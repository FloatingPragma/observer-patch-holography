"""Reconstruct a local clock from the directional response of payments on Duet."""

from collections import Counter
from copy import deepcopy
from itertools import product, pairwise
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.energy_clock import prepare
from model.candidate_laws.duet.openwave.radar import bridge, forced, width
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
SIZE = 20
BASIS = np.eye(5, dtype=complex)
EDGE = (5, 15)


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def operate(sim, a, b, kind, key):
    op = event(sim, sorted((a, b)), int(a > b), kind)
    record, answers = sim.compare(op, Branch(key))
    prob = prod(r["probabilities"][k] for r, k in zip(answers, key, strict=True))
    assert prob > 0
    return record["outcome"], prob, answers


def release(writer, target, extra=0, hand=None):
    loads = np.ones(SIZE, int)
    loads[list(prepare.EDGES[writer])] = [0, 2]
    sim = law.ExponentialRepair(loads, *prepare.graph())
    sim.hands[:] = BASIS[4]
    if hand is not None:
        sim.hands[5] = hand
    sim.reserve2.fill(7 + extra)
    sim.energy2 = sim.total()
    sim.check()
    questions, ticks = Counter(), Counter()
    weight = 1.0

    def ask(a, b, kind, key, outcome):
        nonlocal weight
        observed, prob, answers = operate(sim, a, b, kind, key)
        assert observed == outcome
        questions.update((a, b))
        ticks.update(h["home"] for h in answers[:2] if h["answer"] == "ready")
        weight *= prob * law.OFFER_WEIGHTS[0 if kind == "load" else 2] / 60

    ask(*prepare.EDGES[writer], "load", (0, 0, 2, 2, 4, 4), "strict")
    ask(*prepare.EDGES["A" if writer == "B" else "B"], "load", (0, 0), "quiet")
    for path in prepare.PATHS:
        for a, b in pairwise(path if writer == "A" else path[::-1]):
            if writer == target:
                ask(a, b, "reserve", (0, 1), "waiting")
                ask(a, b, "reserve", (1, 0), "waiting")
            else:
                ask(a, b, "reserve", (0, 0), "transferred")
                ask(a, b, "reserve", (1, 1), "waiting")
    endpoints = set(prepare.A + prepare.B)
    assert questions == Counter({i: 3 if i in endpoints else 4 for i in prepare.ACTIVE})
    assert ticks == Counter({i: 2 for i in prepare.ACTIVE})
    prices = np.full(SIZE, 7 + extra)
    prices[list(prepare.EDGES[target])] += 1
    assert weight > 0 and np.array_equal(sim.reserve2, prices)
    assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) == 1
    assert (
        np.sum(sim.electric**2) == 1
        and sim.electric[event(sim, prepare.EDGES[writer], 0).index] == 1
    )
    sim.check()
    return sim, weight


def trial(sim, a, b, kind):
    """All four possible replies. Only pass the requested outcome to each reader."""
    moving, clock, total = 0.0, 0.0, 0.0
    for key in product((0, 1), repeat=2):
        what, w, answers = operate(deepcopy(sim), a, b, kind, key)
        total += w
        if what == "transferred":
            moving += w
        if next(r["answer"] for r in answers if r["home"] == a) == "ready":
            clock += w
    close(total, 1)
    return moving if kind == "reserve" else clock


def instrument():
    neighbours = forced.verify()["neighbours"]
    adjacency, directions, _, _ = bridge.predict(neighbours)
    A = np.array(adjacency, dtype=int)
    vals, frame = np.linalg.eigh(np.array(directions, dtype=float))
    n = frame[:, -3:] * np.sqrt(vals[-3:])
    close(n @ n.T, np.array(directions, dtype=float))
    vectors = n[neighbours] - n[:, None, :]
    assert np.min(abs(np.linalg.det(vectors))) > 0.2
    # Exact inverse by shell, checked using integer multiplication.
    hops = np.where(A, 1, 99)
    np.fill_diagonal(hops, 0)
    for k in range(SIZE):
        hops = np.minimum(hops, hops[:, k, None] + hops[None, k, :])
    inverse48 = np.array([27, -11, 3, -1, 1, -1])[hops]
    assert np.array_equal(
        inverse48 @ (3 * np.eye(SIZE, dtype=int) + A), 48 * np.eye(SIZE)
    )
    assert np.all(np.sum(abs(inverse48), axis=1) == 88)
    return neighbours, A, vectors, inverse48 / 48


def read(weights, vectors, inverse):
    """The inverse sees 20 determinants and the unit calibration."""
    D = vectors.transpose(0, 2, 1) @ (weights[:, :, None] * vectors) / 3
    B = vectors.transpose(0, 2, 1) @ vectors / 3
    ratios = np.linalg.det(D) / np.linalg.det(B)
    close(ratios, np.prod(weights, axis=1))
    return np.exp(inverse @ np.log(ratios)), ratios


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    neighbours, A, vectors, inverse = instrument()
    cases = {}
    for writer, target, extra in [
        ("A", "A", 0),
        ("B", "A", 0),
        ("A", "B", 0),
        ("B", "B", 0),
        ("A", "A", 1),
    ]:
        sim, chance = release(writer, target, extra)
        weights = np.array(
            [
                [trial(sim, i, j, "reserve") for j in row]
                for i, row in enumerate(neighbours)
            ]
        )
        estimate, ratios = read(weights, vectors, inverse)
        # Withheld load instrument. First contact in the local lists at both ends.
        clocks = np.array(
            [trial(sim, i, row[0], "load") for i, row in enumerate(neighbours)]
        )
        close(estimate, clocks)
        close(weights, estimate[:, None] * estimate[neighbours])
        volume = clocks**3 / np.sqrt(ratios)
        close(2 * np.log(volume), (3 * np.eye(SIZE) - A) @ np.log(clocks))
        cases[writer + target + ("+" if extra else "")] = dict(
            branch=chance,
            determinants=ratios.tolist(),
            predicted=estimate.tolist(),
            load_clock=clocks.tolist(),
            volume=volume.tolist(),
            paid=weights.mean(axis=1).tolist(),
        )
        if (writer, target, extra) == ("A", "A", 0):
            baseline = weights
            # Distort the common frame, including its unit of length.
            skew = np.array([[2.0, 1, 0], [0, 1, 1], [0, 0, 0.5]])
            close(read(weights, vectors @ skew, inverse)[0], estimate)
    for target in "AB":
        for k in ("load_clock", "determinants", "volume", "paid"):
            close(cases["A" + target][k], cases["B" + target][k])
    start = cases["AA"]
    close(cases["AA+"]["volume"], start["volume"])
    close(cases["AA+"]["predicted"], np.exp(-1 / 32) * np.array(start["predicted"]))
    assert start["volume"][5] > start["volume"][13] > start["volume"][0]
    assert start["paid"][5] < start["paid"][13]
    close(start["load_clock"][5], start["load_clock"][13])
    # Another symmetric payment table. Preserve every determinant, break factorization.
    alt = baseline.copy()
    loop = [0, 4, 3, 2, 1, 5, 15, 6, 0]
    for k, (a, b) in enumerate(pairwise(loop)):
        for i, j in ((a, b), (b, a)):
            alt[i, neighbours[i].index(j)] *= np.exp((-1) ** k / 64)
    assert np.min(alt) > 0 and np.max(alt) < 1
    estimated, ratios = read(alt, vectors, inverse)
    close(ratios, start["determinants"])
    close(estimated, start["predicted"])
    errors = abs(alt - estimated[:, None] * estimated[neighbours])
    assert (errors > 1e-9).sum() == 16
    # If failed questions are omitted, every retained trial is a success.
    lost, no_waits = read(np.ones_like(baseline), vectors, inverse)
    close(lost, np.ones(SIZE))
    close(no_waits, np.ones(SIZE))
    assert min(lost - start["predicted"]) > 0.05
    # Independent rate reading by alternating ratios around a pentagon.
    pentagon = [0, 1, 2, 3, 4, 0]
    rates = [baseline[i, neighbours[i].index(j)] for i, j in pairwise(pentagon)]
    close(prod(rates[::2]) / prod(rates[1::2]), estimated[0] ** 2)
    # Equal exposure to the directed setting given it is first at both ends.
    for i, row in enumerate(neighbours):
        for j in row:
            pair = {i, j}
            assert (
                sum(
                    k
                    for op, k in width.SLOTS.items()
                    if pair.intersection(sim.actors(op))
                )
                == 250
            )
            assert width.SLOTS[event(sim, sorted(pair), int(i > j), "reserve")] == 2
    return dict(cases=cases, cycle=loop, max_changed_probability=float(errors.max()))


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Motion and clock comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
