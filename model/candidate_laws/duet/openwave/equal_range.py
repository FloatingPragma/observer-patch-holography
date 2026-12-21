"""A source takes either of two shortest paths. Compare the same two receiver clocks."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import exp, log, prod
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from .histories import distances
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PATHS = ((0, 1, 2, 9, 18), (0, 4, 3, 8, 18))
PRICES = (6, 7, 9)


def ready(q2):
    return exp((duet.GAMMA - q2 / 2) / 16)


def prepare(graph, source, probe, index, q2):
    loads = np.ones(20, int)
    loads[0] += source
    loads[6] += probe
    sim = duet.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[[0, 6, 13, 18]] = [18 if source else 8, q2 + 1, 13, 12]
    for path in PATHS:
        sim.reserve2[list(path[1:-1])] = [9, 10, 11]
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    ticks = [0] * 20
    questions = []
    weight = 1.0

    def ask(op, move=False):
        nonlocal weight
        actors = sim.actors(op)
        if questions:
            assert set(actors).intersection(sim.actors(questions[-1]))
        questions.append(op)
        keys = (0,) * len(actors) + ((2, 4) if move else ())
        row, answers = sim.compare(op, Branch(keys))
        weight *= prod(
            r["probabilities"][i] for r, i in zip(answers, keys, strict=True)
        )
        for h in actors:
            ticks[h] += 1
        if move:
            assert (
                row["outcome"] == "odd"
                and row["before"]["load"] != row["after"]["load"]
            )
        else:
            assert row["before"] == row["after"]
        return row

    def transfer(i, j):
        pair = sorted((i, j))
        assert sim.load[i] != 1 and sim.load[j] == 1
        bit = int(sim.load[pair[0]] < sim.load[pair[1]])
        ask(event(sim, pair, bit), True)
        assert sim.load[i] == 1 and sim.load[j] != 1

    outward = PATHS[index] + (13,)
    for i, j in zip(outward[:-1], outward[1:], strict=True):
        if source:
            transfer(i, j)
        else:
            ask(event(sim, sorted((i, j)), 0))
    # Hold at 13. Read the unused path on the way back to 0.
    ask(event(sim, (13, 18), int(source > 0)))
    back = PATHS[1 - index][::-1]
    for i, j in zip(back[:-1], back[1:], strict=True):
        ask(event(sim, sorted((i, j)), 0))
    transfer(6, 0)
    assert np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    marker = duet.Opportunity("face", 0, 0)
    assert sim.actors(marker) == (0, 1, 2, 3, 4)
    assert ask(marker)["outcome"] == "stable"
    assert sim.load[0] == 1 + probe and sim.load[13] == 1 + source
    assert sim.reserve2[[0, 1, 4]].tolist() == [q2, 9, 9]
    assert [ticks[i] for i in (0, 1, 4)] == [4, 3, 3]
    np.testing.assert_allclose(
        np.linalg.norm(sim.hands[:, 3:], axis=1), 1, atol=1e-12, rtol=0
    )
    # Each specified question meets the preceding one. Marginalize proposals
    # outside all participants still waiting for a specified question.
    remaining = set()
    for op in reversed(questions):
        remaining.update(sim.actors(op))
        kind = 0 if op.kind == "load" else 1
        weight *= duet.OFFER_WEIGHTS[kind] / 60 / float(touch(sim, remaining))
    assert 0 < weight < 1
    return sim, ticks, weight


def receiver(sim, h, cost):
    """The endpoints' first questions after the marker must coincide. All misses count."""
    pair = (0, h)
    assert touch(sim, set(pair)) == Fraction(5, 24)
    setting = duet.OFFER_WEIGHTS[0] / 60 / float(touch(sim, set(pair)))
    q = int(sim.reserve2[0])
    allowed = min(q, 9) - cost >= 6
    hits = joint = 0.0
    for bit, left, right in product(range(2), repeat=3):
        copy = deepcopy(sim)
        op = event(copy, pair, bit)
        row, reports = copy.compare(op, Branch((left, right)))
        probability = (
            setting
            * reports[0]["probabilities"][left]
            * reports[1]["probabilities"][right]
        )
        if left or right:
            assert row["outcome"] == "waiting"
        elif not allowed:
            assert row["outcome"] == "insufficient_reserve"
        elif row["before"] != row["after"]:
            assert row["outcome"] == "odd" and copy.load[h] == sim.load[0]
            assert [r["home"] for r in reports[2:]] == [0, 0]
            assert row["after"]["reserve2"] == [9 - cost, q - cost]
            hits += probability
            # The new holder's ready effect precedes every possible next action.
            trial = deepcopy(copy)
            _, readings = trial.compare(
                event(trial, pair, 0, "reserve"), Branch((0, 0))
            )
            p = readings[1]["probabilities"][0]
            assert abs(p - ready(q - cost)) < 1e-12
            joint += probability * p
            # An immediate reverse is a separate positive branch.
            back, _ = copy.compare(event(copy, pair, 1 - bit), Branch((0, 0)))
            assert back["after"] == row["before"]
    assert abs(hits - setting * ready(q) * ready(9) * allowed) < 1e-12
    return dict(
        proposed_work=cost,
        motion=hits,
        motion_and_ready=joint,
        ready_given_motion=joint / hits if hits else None,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    peers = [np.flatnonzero(row < 0).tolist() for row in graph[1] @ graph[1].T]
    d = distances(peers)
    assert all([d[h][13] for h in path] == [5, 4, 3, 2, 1] for path in PATHS)
    assert duet.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and duet.MINIMUM2 == 6
    rows = {}
    probabilities = []
    for q2, t in product(PRICES, (-1, 1)):
        common = None
        for s in (-1, 0, 1):
            for index in (0, 1):
                sim, ticks, weight = prepare(graph, s, t, index, q2)
                probabilities.append(weight)
                match = sim.reserve2.tolist(), ticks
                if common is None:
                    common = match
                assert common == match
                written, other = PATHS[index][1], PATHS[1 - index][1]
                assert sim.electric[event(sim, (0, written), 0).index] == -s
                assert sim.electric[event(sim, (0, other), 0).index] == 0
                a = receiver(sim, written, 1 + 2 * s * t)
                b = receiver(sim, other, 1)
                diff = round(a["motion"] - b["motion"], 15)
                key = {1: "like", 0: "absent", -1: "opposite"}[s * t]
                result = dict(
                    probe_price=q2 / 2, tested=a, comparison=b, difference=diff
                )
                if q2 == 9:
                    ratio = log(a["motion_and_ready"] / b["motion_and_ready"])
                    assert abs(ratio - s * t / 16) < 1e-12
                    result["joint_log_ratio"] = round(ratio, 12)
                group = rows.setdefault(str(q2 / 2), {})
                assert same(result, group.setdefault(key, result))
    assert rows["3.0"]["opposite"]["difference"] > 0.045
    assert rows["3.5"]["like"]["difference"] < -0.043
    return dict(
        preparations=len(probabilities),
        probability_range=[min(probabilities), max(probabilities)],
        marker_ticks=ticks,
        terminal_distances=[d[h][13] for h in (0, 1, 4)],
        cases=rows,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Equal-range receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
