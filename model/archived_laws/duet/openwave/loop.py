"""Read the phase of a probe at cancellation after a closed traversal."""

from fractions import Fraction as F
from itertools import product
import json
from math import atan2, prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import return_calibration, strict
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
RING = (0, 1, 2, 3, 4, 0)
SOURCE = (9, 2, 3, 8)
FACE = d.Opportunity("face", 7, 4)
OUT = (0, 0, 2, 4)
X = np.array([1, 0, 0, -1, 0])


def settings(sim, prefix, path):
    # Only the first probe edge is disjoint from the complete source list.
    # The second must follow both that edge and the five-home comparison.
    assert set(sim.actors(FACE)) == {2, 3, 8, 9, 18}
    assert all(set(sim.actors(path[0])).isdisjoint(sim.actors(op)) for op in prefix)
    assert not set(sim.actors(path[1])).isdisjoint(sim.actors(FACE))
    assert all(set(sim.actors(a)).intersection(sim.actors(b)) for a, b in zip(path, path[1:]))
    mass = F()
    weights = dict(
        zip(("load", "face", "reserve"), (F(str(x)) / 60 for x in d.OFFER_WEIGHTS), strict=True)
    )
    for i in range(len(prefix) + 1):
        word = prefix[:i] + path[:1] + prefix[i:] + path[1:]
        pending = set()
        p = F(1)
        for op in reversed(word):
            pending.update(sim.actors(op))
            p *= weights[op.kind] / touch(sim, pending)
        mass += p
    return float(mass)


def move(sim, a, b, s):
    return event(sim, sorted((a, b)), int((a < b) == (s < 0)))


def preparation(graph, s, t, axis):
    loads = np.ones(20, int)
    loads[9] += s
    loads[0] += t
    loads[6] -= t
    sim = d.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(13)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = d.basis(axis)[:, 0]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def history(graph, s, t, direction, mode, axis):
    sim = preparation(graph, s, t, axis)
    prob = 1.0
    ticks = [0] * 20
    records = []
    prices = []
    questions = []

    def ask(op, key, expected):
        nonlocal prob
        row, replies = sim.compare(op, Branch(key))
        assert row["outcome"] == expected
        homes = sim.actors(op)
        for home, index in zip(homes, key[: len(homes)], strict=True):
            ticks[home] += int(index == 0)
        if 0 in homes or 6 in homes:
            records.append((op, row["before"], row["after"], key))
        prices.append((homes, row["before"]["reserve2"], row["after"]["reserve2"]))
        prob *= prod(r["probabilities"][k] for r, k in zip(replies, key, strict=True))
        questions.append(op)
        return (sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])) / 2

    route = (9, 18, 8) if mode == "short" else SOURCE
    for i, j in zip(route, route[1:]):
        assert ask(move(sim, i, j, s), OUT, "odd") == 1
    assert sim.load[8] == 1 + s and sim.actors(FACE)[4] == 18
    before = sim.electric.copy()
    wait = int(mode == "written")
    debit = ask(
        FACE, (0, 0, 0, 0, wait), {"written": "waiting", "erased": "released", "short": "stable"}[mode]
    )
    assert debit == -int(mode == "erased")
    assert np.all(sim.divergence @ (sim.electric - before) == 0)
    prefix_length = len(questions)
    order = RING[::direction]
    work = []
    for a, b in zip(order, order[1:]):
        cost = ask(move(sim, a, b, t), OUT, "odd")
        assert sim.load[a] == 1 and sim.load[b] == 1 + t
        work.append(int(cost))
        if {a, b} == {2, 3}:
            # Two native half transfers restore the travelling price.
            for donor in {3: (a, a), 1: (a, b), -1: (b, b)}[cost]:
                ask(event(sim, (2, 3), int(donor == 3), "reserve"), (0, 0), "transferred")
            assert sim.reserve2[b] == 10
    assert work[:2] == work[3:] == [1, 1]
    assert work[2] == (1 + 2 * s * t * direction if mode == "written" else 1)
    assert sim.reserve2[[0, 6]].tolist() == [8, 13]
    assert ticks[0] == 2 and ticks[6] == 0
    assert sim.load[0] == 1 + t and sim.load[6] == 1 - t
    op = event(sim, (0, 6), 0)
    questions.append(op)
    assert sim.electric[op.index] == 0
    chance = prob * settings(sim, questions[:prefix_length], questions[prefix_length:])
    return sim, op, records, work, chance, ticks, prices


def pooled(z):
    return np.stack([z[..., 0] + z[..., 3], z[..., 1], z[..., 2], z[..., 4]])


def terminal(sim, op, theta, circulation, audit):
    branches, outcome = pair_branches(sim, op)
    assert outcome["outcome"] == "strict" and outcome["after"]["load"] == [1, 1]
    u = sim.hands[0]
    v = sim.hands[6]
    pair = np.kron(u, v)
    raw = strict.distribution(branches, [pair])
    if audit:
        strict.direct(sim, op, raw)
    # A relative phase on the probe's two blocks commutes with its entire
    # history before the strict event. Remove only that phase.
    removed = u.copy()
    removed[3:] *= np.exp(-1j * theta * circulation)
    blocked = [np.kron(u * m, v) for m in (np.array([1, 1, 1, 0, 0]), np.array([0, 0, 0, 1, 1]))]
    without = strict.distribution(branches, [np.kron(removed, v)])
    incoherent = strict.distribution(branches, blocked)
    for other in (without, incoherent):
        np.testing.assert_allclose(pooled(other), pooled(raw), atol=1e-12, rtol=0)

    def phase(z):
        return z.sum(axis=(0, 1, 2)) / raw.sum()

    assert abs(phase(incoherent) @ X) < 1e-12
    return float(raw.sum()), phase(raw), phase(without)


def panel(graph, s, t, direction, theta, trajectories):
    local = None
    cases = {}
    z = {}
    for mode in ("short", "erased", "written"):
        data = []
        for axis in (0, 1):
            sim, op, records, work, p, ticks, prices = history(graph, s, t, direction, mode, axis)
            assert trajectories.setdefault((s * t, direction, mode), prices) == prices
            local = records if local is None else local
            assert records == local
            circulation = (sum(work) - 5) // (2 * t)
            hit, answer, off = terminal(sim, op, theta, circulation, s == t == 1 and direction == 1)
            data.append((p * hit, answer, off))
        np.testing.assert_allclose(data[0][0] / data[1][0], 1, atol=1e-12, rtol=0)
        z[mode] = complex(data[0][1] @ X, -(data[1][1] @ X))
        bare = complex(data[0][2] @ X, -(data[1][2] @ X))
        np.testing.assert_allclose(bare, z["short"], atol=1e-12, rtol=0)
        ratio = z[mode] / z["short"]
        np.testing.assert_allclose(ratio, np.exp(1j * theta * circulation), atol=1e-12, rtol=0)
        cases[mode] = dict(
            payments=work,
            matched_ticks={str(h): ticks[h] for h in (0, 1, 2, 3, 4, 6, 8, 9, 18)},
            joint_match=data[0][0],
            phase_at_6=[row[1].tolist() for row in data],
            contrasts=[z[mode].real, -z[mode].imag],
            angle=atan2(ratio.imag, ratio.real),
        )
    assert abs(z["written"] - z["short"]) > 0.01
    return dict(source=s, probe=t, orientation=direction, cases=cases)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    theta = return_calibration.verify()["angle"]
    graph = d.graph()
    trajectories = {}
    panels = [
        panel(graph, s, t, direction, theta, trajectories)
        for s, t, direction in product((1, -1), repeat=3)
    ]
    assert len(trajectories) == 12
    return dict(calibrated_angle=theta, matched_price_pairs=len(trajectories), panels=panels)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Closed traversal changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
