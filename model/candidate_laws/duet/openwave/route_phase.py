"""Predict a two-probe phase using their replies and prices without edge labels."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, WORK, event
from ..receipts import same
from . import second_phase as paired, work_phase

RECEIPT = Path(__file__).with_suffix(".json")
ETA = sum(w[0, 0] * w[3, 3] for w in WORK)


def track(records, sign):
    """Follow one probe. No edge register, outgoing detector tag or other hand."""
    h = 6 if sign == 1 else 5
    v = (paired.UNIT[0] + paired.UNIT[3]) / np.sqrt(2)
    extra = moves = ticks = waits = 0
    for rec in records:
        if h not in rec["homes"]:
            continue
        k = rec["homes"].index(h)
        q = rec["before"][k] / 2
        price = q - np.array([0, 1, 1, law.GAMMA, law.GAMMA])
        if rec["answers"][k] == "ready":
            ticks += 1
            v *= np.exp((1j - 0.5) * law.BETA * price)
        else:
            waits += 1
            v *= np.sqrt(1 - np.exp(-law.BETA * price))
        v /= np.linalg.norm(v)
        if rec["kind"] != "load" or rec["outcome"] in (
            "waiting",
            "insufficient_reserve",
        ):
            continue
        angle = (1 - 2 * k) * (2 * rec["choice"] - 1) * np.pi / 6
        v = law.pulse(rec["port"], angle) @ v
        if rec["moved"]:
            h = rec["homes"][1 - k]
            if rec["outcome"] != "strict":
                moves += 1
                debit = (sum(rec["before"]) - sum(rec["after"])) / 2
                extra += (debit - 1) / 2
    axis = 1 if h % 2 == 0 else 1j
    response = 2 * ETA * (axis * v[0]).conjugate() * v[3]
    return response, dict(
        end=h, ticks=ticks, waits=waits, moves=moves, extra=int(extra)
    )


def predict(records, theta):
    plus, p = track(records, 1)
    minus, n = track(records, -1)
    end = records[-1]
    assert end["outcome"] == "strict"
    credit = (sum(end["after"]) - sum(end["before"])) / 2
    indices = (credit - 1 - p["extra"] - n["extra"], p["extra"] - n["extra"])
    ref = np.array([minus * plus.conjugate(), -minus * plus]) / 2
    return ref * np.exp(1j * theta * np.array(indices)), dict(
        plus=p,
        minus=n,
        credit=int(credit),
        indices=list(map(int, indices)),
        blank=[[float(z.real), float(z.imag)] for z in ref],
    )


def route(graph, e, variant, theta):
    sim = paired.opening(graph, e, 1, 8)
    if variant == "cross":
        sim.reserve2[6] = 10
        sim.energy2 = sim.total()
        sim.check()
    records = []
    chance = 1.0

    def step(i, j, bit, kind="load", answers=(0, 0), terminal=False):
        nonlocal chance
        op = event(sim, (i, j), bit, kind)
        if terminal:
            rec = deepcopy(sim).apply(op)
            ready = ["ready", "ready"]
        else:
            draw = Branch(answers)
            rec, replies = sim.compare(op, draw)
            chance *= (6.5 if kind == "load" else 1) / 600
            for a, k in zip(replies, draw.indices, strict=True):
                chance *= a["probabilities"][k]
            ready = [a["answer"] for a in replies[:2]]
        records.append(
            dict(
                homes=[i, j],
                kind=kind,
                choice=bit,
                port=int(sim.mesh.port[op.index]),
                answers=ready,
                before=rec["before"]["reserve2"],
                after=rec["after"]["reserve2"],
                moved=rec["before"]["load"] != rec["after"]["load"],
                outcome=rec["outcome"],
            )
        )
        return op

    step(0, 1, 0)
    if variant == "left":
        step(6, 15, 0, "reserve")
        step(6, 15, 0)
        op = step(5, 15, 0, terminal=True)
    else:
        step(0, 6, 1)
    if variant == "cross":
        step(1, 5, 1, "reserve", (0, 1))
        step(1, 5, 1, "reserve")
        step(1, 5, 1, "reserve")
        step(0, 1, 0)
        op = step(1, 5, 1, terminal=True)
    elif variant != "left":
        step(1, 5, 0)
        for i, bit in ((0, 1), (1, 0)):
            step(i, 6 - i, 1 - bit if variant[i] else bit)
            step(i, 6 - i, bit)
        op = step(0, 1, 0, terminal=True)
    forecast, data = predict(records, theta)
    rotated = next(h for h in sim.actors(op) if sim.load[h] == 0)
    prob, stats, _ = paired.decompose(sim, op, rotated)
    chance *= 6.5 / 600 * prob
    assert chance > 0
    for i, name in enumerate(("same", "opposite")):
        paired.check(
            stats[name], [(u * forecast[i]).real for u in (1, 1j, paired.HELD)]
        )
    return dict(
        field=e, case=variant, weight=float(chance), **data, **stats, records=records
    )


def collect(theta=None):
    if not __debug__:
        raise RuntimeError("Use assertions")
    if theta is None:
        theta = work_phase.verify()["unit_angle"]
    graph = law.graph()
    cases = []
    for e in (1, -1):
        for p, n in product((0, 1), repeat=2):
            case = route(graph, e, [p, n], theta)
            assert case["indices"] == [2 * e + p + n, n - p]
            cases.append(case)
        case = route(graph, e, "cross", theta)
        assert case["indices"] == [e, -e]
        cases.append(case)
        case = route(graph, e, "left", theta)
        assert case["indices"] == [0, 0] and case["minus"]["end"] == 15
        cases.append(case)
    return dict(cases=cases)


def verify(theta=None):
    data = collect(theta)
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Two-probe phase forecast changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
