"""A calibrated three-level transport test across two signed exchanges."""

from copy import deepcopy
from itertools import product
import json
from math import exp, pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import circuit_clock as clock, current
from .ring_locality import addresses

RECEIPT = Path(__file__).with_suffix(".json")
# Ten probe words, then an eleventh for a prediction. 0 and 5 are ports.
WORDS = ("", "nnnn", "0000", "55", "0nn", "nn", "5n", "nn00", "05", "n5", "50")
INDEX = np.triu_indices(3, 1)


def adj(a, iv):
    return np.vectorize(lambda z: iv.mpc(z.real, -z.imag), otypes=[object])(a.T)


def row(effect):
    """Trace pairing with the triplet density and upper weight."""
    off = effect[INDEX]
    return (
        [x.real for x in effect.diagonal()[:4]]
        + [2 * x.real for x in off]
        + [2 * x.imag for x in off]
    )


def certificate():
    turns, _, ready, _ = current.frame()
    iv = ready[0, 0].ctx
    # Relative to Q=3.5, the filter at Q=4 includes this extra scalar.
    scalar = iv.exp((iv.mpc(0, 1) - iv.mpf("0.5")) / 32)
    effects = []
    for word in WORDS:
        step = np.eye(5, dtype=object)
        active = "0"
        for letter in word:
            if letter == "n":
                step = ready @ step
            else:
                if letter != active:
                    step = (ready @ ready @ step) * scalar
                    active = letter
                step = turns[int(active), -1] @ ready @ step
        step = ready @ step
        effects.append(row(adj(step, iv) @ step))
    current.certify_span(effects[:10])
    target = (turns[5, 1] @ turns[1, 1])[:3, :3]
    # Four traveller filters at 4, 3.5, 3 and 4. The remaining common
    # scalar cancels out of both scores.
    path = (ready @ ready @ turns[5, 1] @ ready @ turns[1, 1] @ ready)[:3, :3]
    test = adj(target, iv) @ path
    norm = sum(abs(z) ** 2 for z in path.flat)
    score = (1 + abs(sum(test.diagonal())) ** 2 / norm) / 4
    erased = (1 + sum(abs(z) ** 2 for z in test.diagonal()) / norm) / 4
    assert iv.mpf("0.98821") < score < iv.mpf("0.98823")
    assert iv.mpf("0.49980") < erased < iv.mpf("0.49982")
    return (
        np.vectorize(current.midpoint, otypes=[float])(effects),
        current.as_complex(target),
        current.midpoint(score),
        current.midpoint(erased),
    )


def preparations():
    """Four orthonormal bases in dimension three, with their second moment."""
    j = np.arange(3)
    states = np.vstack(
        (
            np.eye(3),
            [
                np.exp(2j * pi * (a * j * j + b * j) / 3) / np.sqrt(3)
                for a, b in product(range(3), repeat=2)
            ],
        )
    )
    pairs = np.array([np.kron(v, v) for v in states])
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    clock.check(pairs.T @ pairs.conj(), np.eye(9) + swap)
    return states


def launch(graph, ray):
    sim = clock.opening(graph, np.r_[ray, 0, 0], listeners=False)
    slots = [
        event(sim, (0, 1), 0),
        event(sim, (0, 1), 1, "reserve"),
        event(sim, (0, 4), 0, "reserve"),
        event(sim, (3, 4), 1),
        event(sim, (0, 4), 0),
        law.Opportunity("face", 0, 0),
        event(sim, (0, 6), 0, "reserve"),
    ]
    outcomes = (
        "strict",
        "transferred",
        "transferred",
        "odd",
        "odd",
        "released",
        "transferred",
    )
    probability = 1.0
    for op, out in zip(slots, outcomes, strict=True):
        row, mass = clock.visit(sim, op, True)
        assert row["outcome"] == out
        probability *= mass
        if out == "odd":
            assert row["before"]["electric"] == [0]
            assert row["port"] == (1 if op.choice else 5)
    assert sim.load[0] == 0 and sim.load[10] == 2
    assert tuple(sim.reserve2[[0, 4, 6]]) == (7, 6, 7)
    clock.check(abs(sim.hands[[4, 6], 4]), 1)
    return sim, slots, probability


def observe(seed, prefix, probability, word):
    sim = deepcopy(seed)
    slots = list(prefix)
    partners = 1.0

    def ask(peer, bit, outcome):
        nonlocal partners, probability
        kind = "load" if outcome == "odd" else "reserve"
        op = event(sim, (0, peer), bit, kind)
        slots.append(op)
        price = sim.reserve2[peer] / 2
        partners *= exp((law.GAMMA - price) / 16)
        row, mass = clock.visit(sim, op, False)
        assert row["outcome"] == outcome
        if kind == "load":
            assert row["port"] == (0 if peer == 6 else 5)
            assert row["before"] == row["after"]
        probability *= mass

    active = 6
    for letter in word:
        if letter == "n":
            ask(10 - active, 1, "empty_reserve")
        else:
            peer = 6 if letter == "0" else 4
            if peer != active:
                ask(active, 1, "transferred")
                ask(peer, 0, "transferred")
                active = peer
            ask(active, 0, "odd")
        assert sim.reserve2[0] == 7
    # Keep 4 pending through the cut regardless of the word.
    slots.append(event(sim, (0, 4), 1, "reserve"))
    _, answers = sim.compare(slots[-1], Branch((0, 0)))
    assert answers[0]["home"] == 0
    probability *= answers[0]["probabilities"][0]
    return probability, partners, slots


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    effects, target, expected, control = certificate()
    states = preparations()
    for i, ray in enumerate(states):
        trial = launch(graph, ray)
        if i == 0:
            weights = np.array(
                [addresses(trial[0], observe(*trial, w)[2]) for w in WORDS]
            )
            joint = np.zeros((len(states), len(WORDS)))
            normalizers = np.zeros_like(joint)
            accepted = np.zeros(len(states))
        accepted[i] = trial[-1]
        for j, word in enumerate(WORDS):
            p, partner, _ = observe(*trial, word)
            joint[i, j] = p * weights[j]
            normalizers[i, j] = partner * weights[j]
    clock.check(normalizers, np.tile(normalizers[0], (len(states), 1)))

    # Use unnormalized successes, including different launch efficiencies.
    readings = joint / normalizers
    fitted = np.linalg.solve(effects[:10], readings[:, :10].T).T
    held = fitted @ effects[-1]
    np.testing.assert_allclose(held, readings[:, -1], atol=1e-12, rtol=1e-12)
    np.testing.assert_allclose(
        fitted[:, :4].sum(axis=1), accepted, atol=1e-12, rtol=1e-12
    )
    np.testing.assert_allclose(fitted[:, 3], 0, atol=1e-12, rtol=0)
    ideals = []
    for ray in states:
        v = target @ ray
        e = np.zeros((5, 5), complex)
        e[:3, :3] = np.outer(v, v.conj())
        ideals.append(row(e))

    def score(data):
        return float(np.sum(np.asarray(ideals) * data) / data[:, :4].sum())

    live = score(fitted)
    dephased = score(abs(states) ** 2 @ fitted[:3])
    np.testing.assert_allclose(
        [live, dephased], [expected, control], atol=2e-10, rtol=0
    )
    return dict(
        rank=10,
        quantum_rank_lower=3,
        words=list(WORDS),
        fidelity=expected,
        dephased=control,
        rank_one_bound=0.5,
        rank_two_bound=0.75,
        accepted_given_settings=accepted.tolist(),
        settings=weights.tolist(),
        auxiliaries=(normalizers[0] / weights).tolist(),
        per_opening=joint.tolist(),
        forecast=held.tolist(),
        measured=readings[:, -1].tolist(),
        min_log10=float(np.log10(np.min(joint))),
        max_log10=float(np.log10(np.max(joint))),
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Coherent transfer readings changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
