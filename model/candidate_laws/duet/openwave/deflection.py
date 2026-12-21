"""The probe did not traverse the source path. See DEFLECTION.md."""

from copy import deepcopy
import json
from itertools import product
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ROUTE = (0, 1, 2, 3, 8)
PROBE = 4
TARGETS = (0, 3)
FACE = d.Opportunity("face", 0, 1)
PRICES = (6, 7, 9)


def compare(sim, op, key):
    row, read = sim.compare(op, Branch(key))
    weight = float(np.prod([x["probabilities"][i] for i, x in zip(key, read, strict=True)]))
    assert weight > 0
    return row, weight


def prepare(graph, source, probe, mode, q2):
    moving = mode in ("release", "wait")
    loads = np.ones(20, int)
    loads[4] += probe
    loads[0 if moving else 8] += source
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[4] = q2
    sim.reserve2[list(ROUTE)] = [10, q2 + 1, 7, 7, q2 + 1] if moving else [q2, 6, 6, q2, 6]
    sim.energy2 = sim.total()
    sim.check()
    assert sim.actors(FACE) == (0, 1, 2, 3, 4)
    actors = set(sim.actors(FACE))
    weight = 1.0
    ticks = {h: 0 for h in actors}
    if moving:
        for i, j in zip(ROUTE[:-1], ROUTE[1:], strict=True):
            op = event(sim, (i, j), int(source < 0))
            row, p = compare(sim, op, (0, 0, 2, 4))
            assert row["outcome"] == "odd" and row["after"]["load"] == [1, 1 + source]
            assert row["after"]["electric"] == [-source]
            weight *= p * d.OFFER_WEIGHTS[0] / 60 / float(touch(sim, actors | {8}))
            ticks[i] += 1
            if j != 8:
                ticks[j] += 1

    edges = [event(sim, (h, 4), 0).index for h in TARGETS]
    assert ticks[4] == 0 and not sim.electric[edges].any()
    key = (0, int(mode == "wait"), 0, 0, 0)
    before = sim.electric.copy()
    row, p = compare(sim, FACE, key)
    weight *= p * d.OFFER_WEIGHTS[1] / 60 / float(touch(sim, actors))
    assert (
        row["outcome"]
        == dict(release="released", wait="waiting", static="stable", absent="stable")[mode]
    )
    for h, reply in enumerate(key):
        ticks[h] += 1 - reply
    assert np.all(sim.reserve2[[0, 3, 4]] == q2)
    assert sim.load[[0, 3, 4, 8]].tolist() == [1, 1, 1 + probe, 1 + source]
    assert int(before @ before - sim.electric @ sim.electric) == int(mode == "release")
    delta = sim.electric - before
    assert np.all(sim.divergence @ delta == 0)
    assert sim.electric[edges].tolist() == ([-source, source] if mode == "release" else [0, 0])
    assert all(np.linalg.norm(sim.hands[h, :3]) < 1e-12 for h in (0, 3, 4))
    return sim, dict(
        weight=weight, edge_04_34=sim.electric[edges].tolist(), ticks_0_3_4=[ticks[h] for h in (0, 3, 4)]
    )


def hit(sim, target, probe, price2, expected):
    # Target is always the lower endpoint. Choice 1 transfers a double.
    op = event(sim, (target, PROBE), int(probe > 0))
    setting = d.OFFER_WEIGHTS[0] / 60 / float(touch(sim, {target, PROBE}))
    assert sim.reserve2[target] == sim.reserve2[4] == price2
    predicted = expected <= price2 - 6
    ops, _ = pair_branches(sim, op)
    pair = np.kron(sim.hands[target], sim.hands[4])
    chance = sum(float(np.linalg.norm(k @ pair) ** 2) for key, k in ops.items() if key[:2] == (0, 0))
    all_ready = exp((2 * d.GAMMA - price2) / 16)
    assert abs(chance - all_ready) < 1e-12
    row, read = sim.compare(op, Branch((0, 0)))
    assert abs(read[0]["probabilities"][0] * read[1]["probabilities"][0] - chance) < 1e-12
    if not predicted:
        assert row["outcome"] == "insufficient_reserve" and row["before"] == row["after"]
        return dict(target=target, hit=0.0, attempted_cost=expected)
    assert row["outcome"] == "odd" and sim.load[target] == 1 + probe
    work = (sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])) / 2
    assert work == expected
    assert int(sim.reserve2[target]) == price2 - expected
    assert read[-1]["home"] == 4
    _, reports = sim.compare(event(sim, (target, 4), 0, "reserve"), Branch((0, 0)))
    ready = reports[0]["probabilities"][0]
    assert abs(ready - exp((d.GAMMA - (price2 - expected) / 2) / 16)) < 1e-12
    return dict(target=target, hit=setting * chance, work=work, next_ready=ready)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    cases = []
    for q2, t, mode in product(PRICES, (-1, 1), ("release", "wait", "static", "absent")):
        for s in [0] if mode == "absent" else (-1, 1):
            sim, prep = prepare(graph, s, t, mode, q2)
            st = s * t if mode == "release" else 0
            arms = [
                hit(deepcopy(sim), h, t, q2, 1 + r * 2 * st)
                for h, r in zip(TARGETS, (-1, 1), strict=True)
            ]
            rates = [a["hit"] for a in arms]
            difference = rates[0] - rates[1]
            unit = 13 / 250 * exp((2 * d.GAMMA - q2) / 16)
            assert abs(difference - (unit * st if q2 < 9 else 0)) < 1e-12
            cases.append(
                dict(
                    q2=q2,
                    source=s,
                    probe=t,
                    mode=mode,
                    preparation=prep,
                    arms=arms,
                    contrast=difference,
                    unconditional_score=difference * prep["weight"],
                )
            )
    return dict(cases=cases)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Source and probe comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
