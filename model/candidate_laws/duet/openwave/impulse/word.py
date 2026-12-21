"""Read complete out-and-back hit probabilities, summing all work and phase tags."""

from fractions import Fraction as F
from itertools import pairwise, product
import json
from math import exp, log
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same
from model.candidate_laws.duet.quantum import instrument
from model.candidate_laws.duet.openwave.release import touch

GRAPH = law.graph()


def schedule(sim, route, sign):
    questions = [instrument.event(sim, (0, 1), 0)]

    def move(a, b):
        return instrument.event(sim, sorted((a, b)), int((a > b) == (sign > 0)))

    questions.append(move(6, 0))
    questions.extend(move(a, b) for a, b in pairwise(route + route[-2::-1]))
    return questions


def factor(sim, questions):
    active = set()
    p = F(1)
    for item in reversed(questions):
        active.update(sim.actors(item))
        p *= F(13, 1200) / touch(sim, active)
    return p


def near(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=4e-12)


def prepare(s, t, input_hand):
    loads = [1] * 20
    loads[0], loads[1], loads[6] = 1 + s, 1 - s, 1 + t
    sim = law.ExponentialRepair(loads, *GRAPH)
    sim.reserve2[:] = 12
    sim.energy2 = sim.total()
    sim.hands[:2] = np.eye(5)[4]
    if input_hand == "upper":
        sim.hands[:] = np.eye(5)[4]
    else:
        assert input_hand == "ordinary"
    return sim


def step(sim, hands, item):
    operators, record = instrument.pair_branches(sim, item)
    a, b = sim.actors(item)
    incoming = np.kron(hands[a], hands[b])
    outgoing = np.zeros_like(incoming)
    for choice, op in operators.items():
        if choice[:2] == (0, 0):
            outgoing += op @ incoming @ op.conj().T
    # Start the writer in the upper block so its strict sign is global.
    # The other exchanges factor on arbitrary product inputs, even on return.
    prob = float(np.trace(outgoing).real)
    assert 0 < prob <= 1
    out = (outgoing / prob).reshape((5,) * 4)
    hands[a] = np.trace(out, axis1=1, axis2=3)
    hands[b] = np.trace(out, axis1=0, axis2=2)
    near(np.kron(hands[a], hands[b]) * prob, outgoing)
    assert sim.apply(item) == record
    assert record["before"]["load"] != record["after"]["load"]
    return prob


def run(s, t, route, input_hand):
    sim = prepare(s, t, input_hand)
    hands = [np.outer(v, v.conj()) for v in sim.hands]
    settings = schedule(sim, route, t)
    offered = factor(sim, settings)
    paid = []
    rates = []
    prices = []
    for k, item in enumerate(settings):
        a, b = sim.actors(item)
        prices.append(int(sim.reserve2[a] + sim.reserve2[b]))
        before = int(sim.reserve2.sum())
        rates.append(step(sim, hands, item))
        paid.append((before - int(sim.reserve2.sum())) // 2)
        if k == 1:
            start = tuple(x.copy() for x in (sim.reserve2, sim.load, sim.electric))
            assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert all(
        np.array_equal(x, y)
        for x, y in zip(start, (sim.reserve2, sim.load, sim.electric), strict=True)
    )
    assert paid[2:] == [-c for c in paid[2:][::-1]]
    resume = instrument.event(sim, (0, 6), int(t < 0))
    next_p = step(sim, hands, resume)
    assert int(sim.load[6]) == 1 + t
    return dict(
        ready=list(map(float, rates)),
        paid=paid,
        incoming_halves=prices,
        offer_factor=str(offered),
        prescribed=float(np.prod(rates)),
        free=float(offered) * float(np.prod(rates)),
        after=next_p,
    )


def collect():
    report = {}
    for t, hand, route in product(
        (1, -1),
        ("upper", "ordinary"),
        ((0, 1), (0, 1, 2), (0, 1, 5), (0, 4), (0, 4, 3)),
    ):
        pos = run(t, t, route, hand)
        neg = run(-t, t, route, hand)
        assert pos["offer_factor"] == neg["offer_factor"]
        d = len(route) - 1
        writing = route[1] == 1
        gap = 4 if writing else 0
        assert pos["paid"][2] - neg["paid"][2] == gap
        dq = [
            (b - a) / 2
            for a, b in zip(pos["incoming_halves"], neg["incoming_halves"], strict=True)
        ]
        near(
            [log(a / b) for a, b in zip(pos["ready"], neg["ready"], strict=True)],
            law.BETA * np.array(dq),
        )
        near(sum(dq), gap * d)
        near(pos["after"], neg["after"])
        ratio = pos["free"] / neg["free"]
        near(ratio, exp(law.BETA * gap * d))
        name = f"{t} {hand} " + "-".join(map(str, route))
        report[name] = dict(
            like=pos, opposite=neg, ratio=ratio, work=log(ratio) / (law.BETA * d)
        )
    return report


RECEIPT = Path(__file__).with_suffix(".json")


def verify():
    if not __debug__:
        raise RuntimeError("Use assertions")
    data = collect()
    assert same(data, json.loads(RECEIPT.read_text()))
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(collect(), indent=2) + "\n")
    print(json.dumps(verify(), indent=2))
