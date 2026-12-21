"""Strict phase transfer after waiting or a funded excursion by the incoming vacancy."""

from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches, WORK
from ..receipts import same
from . import joint_phase as joint
from . import strict

RECEIPT = Path(__file__).with_suffix(".json")


def prefix(graph, s, r, route):
    sim, _ = joint.opening(graph, s, r)
    ticks = [0, 0]
    weight = 1.0
    steps = []
    if route == "wait":
        steps.append(("load", (0, 1), 1, (1, 0)))
    elif route in ("return", "stationary"):
        payments = [((0, 6), 1), ((1, 5), 1), ((0, 1), 1), ((0, 4), 0)]
        steps.extend(("reserve", pair, bit, (0, 0)) for pair, bit in payments)
        if route == "return":
            steps.extend(("load", (0, 4), bit, (0, 0)) for bit in (1, 0))
        else:
            steps.extend(("reserve", (0, 4), bit, (0, 0)) for bit in (0, 1))
        steps.extend(
            ("reserve", pair, 1 - bit, (0, 0)) for pair, bit in reversed(payments)
        )
    initial = sim.reserve2.copy()
    prices = [[], []]
    for kind, pair, bit, mask in steps:
        op = event(sim, pair, bit, kind)
        draw = Branch(mask)
        before = sim.load.copy()
        reserve = sim.reserve2.copy()
        row, answers = sim.compare(op, draw)
        for h in (0, 1):
            owner = int(np.flatnonzero(before == 0)[0]) if h == 0 else 1
            if owner in pair and mask[pair.index(owner)] == 0:
                ticks[h] += 1
                prices[h].append(float(reserve[owner]) / 2)
        for answer, k in zip(answers, draw.indices, strict=True):
            weight *= answer["probabilities"][k]
        if kind == "reserve":
            assert row["outcome"] == "transferred"
        elif route == "return":
            assert row["outcome"] == "odd" and before[0] != sim.load[0]
        else:
            assert row["outcome"] == "waiting"
    assert not sim.electric.any() and np.array_equal(sim.reserve2, initial)
    assert np.array_equal(sim.load, sim.initial) and len(steps) < 12
    return sim, ticks, float(weight), prices


def quadratures(sim, op):
    """Build the two isolated probe gains without applying the joint sign."""
    assert sim.electric[op.index] == 0
    turns = law.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * pi / 6)
    factors = []
    for h, turn in enumerate((turns, turns.conj().T)):
        _, (ready, _) = sim.readiness_amplitudes(sim.store_levels(h))
        z = turn @ (ready * sim.hands[h])
        z /= np.linalg.norm(z)
        rays = np.stack([w @ z for w in WORK])
        phase = 1 if (1 - h) % 2 == 0 else 1j
        factors.append(2 * (rays[:, 3] * rays[:, 0].conj() / phase).imag)
    return factors[::-1]


def table(graph, route, bit):
    ref, ticks, weight, prices = prefix(graph, 1, 1, route)
    op = event(ref, (0, 1), bit)
    ops, row = pair_branches(ref, op)
    assert row["outcome"] == "strict"
    d0, d1 = quadratures(ref, op)
    term = np.einsum("i,j,k,l->ijkl", d0, d1, joint.X, joint.X) / 4
    conditional = []
    success = []
    for s in (1, -1):
        trials = []
        for r in (1, -1):
            sim, clock, p, schedule = prefix(graph, s, r, route)
            assert prices == schedule
            joint.check(p, weight)
            assert clock == ticks
            ray = np.kron(sim.hands[0], sim.hands[1])
            trials.append(strict.distribution(ops, [ray]))
        whole = np.mean(trials, axis=0)
        success.append(whole.sum())
        conditional.append(whole / whole.sum())
    joint.check(success[0], success[1])
    joint.check(conditional[0] - conditional[1], 2 * term)
    joint.check(conditional[0].sum(axis=2), conditional[1].sum(axis=2))
    joint.check(conditional[0].sum(axis=3), conditional[1].sum(axis=3))
    measured = [float(joint.X @ arm.sum(axis=(0, 1)) @ joint.X) for arm in conditional]
    factor = float(d0.sum() * d1.sum())
    joint.check(measured, [factor, -factor])
    # Follow the probes' first incoming movements. Keep every strict
    # output in the denominator, including those outside the mixed rays.
    ref.compare(op, Branch((0, 0)))
    left = joint.transfer(ref, (0, 6), 1, 0)
    right = joint.transfer(ref, (1, 5), 1, 0)
    outside = [left.T @ arm.sum(axis=(0, 1)) @ right for arm in conditional]
    for axis in (0, 1):
        joint.check(outside[0].sum(axis=axis), outside[1].sum(axis=axis))
    normalized = [float(joint.X @ v @ joint.X / v.sum()) for v in outside]
    estimate = factor * (left[0] @ joint.X) * (right[0] @ joint.X) / outside[0].sum()
    joint.check(normalized, [estimate, -estimate])
    return dict(
        route=route,
        setting=bit,
        prior_holder_ticks=ticks,
        prior_tick_prices=prices,
        ready=float(success[0]),
        quadratures=[float(d0.sum()), float(d1.sum())],
        product=measured,
        outside_product=normalized,
        both_moves_ready=float(outside[0].sum()),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    rows = [
        table(graph, route, bit)
        for route, bit in product(("direct", "wait", "return", "stationary"), (1, 0))
    ]
    joint.check(rows[0]["product"][0], joint.ETA**2)
    for i in (4, 5):
        assert rows[i]["prior_tick_prices"] == rows[i + 2]["prior_tick_prices"]
        assert rows[i]["outside_product"][0] < 0 < rows[i + 2]["outside_product"][0]
    return dict(rows=rows)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Moving launch gains changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
