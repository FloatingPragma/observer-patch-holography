"""Unscheduled second ready answers at fixed prices, including all earlier source replies."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
OFFER = law.OFFER_WEIGHTS[0] / 60


def opening(receiver, third, charge, *, opposite=False):
    a = np.ones(20, int)
    if charge:
        a[[0, receiver, third]] += charge
        if opposite:
            a[receiver] = 1 - charge
    sim = law.ExponentialRepair(a, *law.graph())
    sim.reserve2.fill(6)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[receiver] = np.eye(5)[0]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def questions(sim, home):
    for i, pair in enumerate(sim.mesh.pair):
        if home in pair:
            for bit in (0, 1):
                yield law.Opportunity("load", i, bit)


def precursor(sim, receiver):
    """Linear map including the probability the next relevant offer misses the receiver."""
    both = float(touch(sim, {0, receiver}))
    miss = 1 - float(touch(sim, {receiver})) / both
    p, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(0))
    r, w = np.diag(ready[:3]), np.diag(wait[:3])
    # Vectorize matrices in row-major order.
    def channel(a):
        return np.kron(a, a.conj())

    free = channel(r)
    step = miss * (channel(w) + free)
    for op in questions(sim, 0):
        if receiver in sim.actors(op):
            continue
        row = deepcopy(sim).apply(op)
        assert row["before"] == row["after"]
        if row["outcome"] == "quiet":
            u = law.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * np.pi / 6)
            step += (OFFER / both) * p[4] * (channel(u[:3, :3] @ r) - free)
        else:
            assert row["outcome"] == "insufficient_reserve"
    return miss, step


def replay(sim, receiver, rho, p):
    """Check each turn and wait with the actual comparison on a mixture of input rays."""
    weights, rays = np.linalg.eigh(rho)
    assert min(weights) > -1e-12
    total = p[0]
    for op in questions(sim, receiver):
        value = 0.0
        for weight, ray in zip(weights, rays.T, strict=True):
            if weight <= 0:
                continue
            for key in product(range(2), repeat=2):
                trial = deepcopy(sim)
                trial.hands[0, :3], trial.hands[0, 3:] = ray, 0
                row, answers = trial.compare(op, Branch(key))
                assert row["before"] == row["after"] and len(answers) == 2
                mass = np.prod([a["probabilities"][k] for a, k in zip(answers, key, strict=True)])
                # Until the receiver's second question nothing can affect its hand.
                value += weight * mass * (abs(trial.hands[receiver]) ** 2 @ p)
        total += OFFER / float(touch(sim, {receiver})) * (value - p[0])
    return float(total)


def prior(phase, miss, step):
    x = np.array([0, 1, phase], dtype=complex) / np.sqrt(2)
    source = np.outer(x, x.conj()).ravel()
    avg = (1 - miss) * np.linalg.solve(np.eye(9) - step, source)
    # Independent finite sum with an explicit bound on the omitted probability.
    v = source
    for _ in range(60):
        v = (1 - miss) * source + step @ v
    assert miss**60 < 1e-17
    np.testing.assert_allclose(avg, v, rtol=0, atol=1e-13)
    rho = avg.reshape(3, 3)
    assert abs(np.trace(rho) - 1) < 1e-12
    return rho


def second(sim, receiver, phase, miss, step):
    rho = prior(phase, miss, step)
    p = sim.readiness_amplitudes(sim.store_levels(receiver))[0]
    source_ready = float(p[:3] @ rho.diagonal().real)
    gain = 0.0
    for op in questions(sim, receiver):
        a, b = sim.actors(op)
        if sim.load[a] != sim.load[b]:
            continue
        sign = 1 if a == receiver else -1
        u = law.pulse(int(sim.mesh.port[op.index]), sign * (2 * op.choice - 1) * np.pi / 6)
        partner = source_ready if 0 in (a, b) else p[4]
        gain += OFFER * partner * (1 - abs(u[0, 0]) ** 2)
    second_ready = float(p[0] + p[0] * (p[1] - p[0]) * gain / float(touch(sim, {receiver})))
    check = replay(sim, receiver, rho, p)
    assert abs(second_ready - check) < 1e-12
    return dict(source_ready=source_ready, second=second_ready, replay=check)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    panels = []
    cases = [(r, None, 0) for r in (6, 4, 1, 13)]
    cases += [(6, j, t) for j in (4, 1, 13) for t in (-1, 1)]
    for receiver, third, charge in cases:
        sim = opening(receiver, third, charge)
        miss, step = precursor(sim, receiver)
        plus, minus = [second(sim, receiver, u, miss, step) for u in (1j, -1j)]
        delta = plus["second"] - minus["second"]
        if (not charge and receiver in (6, 4)) or third == 4:
            assert delta > 1e-8
        else:
            assert abs(delta) < 1e-13
        panels.append(dict(
            receiver=receiver, third=third, charge=charge, source_only=miss,
            positive=plus, negative=minus, contrast=delta,
        ))
    for k in (4, 6, 8):
        assert abs(panels[k]["contrast"] - panels[k + 1]["contrast"]) < 1e-13
    return dict(panels=panels)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Unscheduled receiver probabilities changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
