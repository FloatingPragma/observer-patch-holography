"""Conditional Duet contact records and an exact real-flow comparison on L0."""

import json
from fractions import Fraction
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
SHORT = [0, 4, 7, 17, 12]
LONG = [0, 1, 2, 9, 18, 13, 12]


def real_flow(graph):
    """Subtract two radial Green columns. Check every source by exact arithmetic."""
    mesh, incidence, _ = graph
    laplace = incidence @ incidence.T
    n = mesh.n
    distance = np.where(laplace < 0, 1, n)
    np.fill_diagonal(distance, 0)
    for k in range(n):
        distance = np.minimum(distance, distance[:, k, None] + distance[None, k, :])
    drop = [Fraction()]
    for r in range(1, distance.max() + 1):
        outside = distance[0] >= r
        crossing = outside[mesh.pair].sum(axis=1) == 1
        drop.append(drop[-1] + Fraction(int(outside.sum()), n * int(crossing.sum())))
    green = -np.asarray(drop)[distance]
    np.testing.assert_array_equal(laplace @ green, np.eye(n, dtype=int) - Fraction(1, n))
    return distance, [str(2 * v) for v in drop]


class History:
    """One positive branch of the ordinary lottery. Local budgets supply the work."""

    def __init__(self, graph, sign, partner=6):
        loads = np.ones(graph[0].n, int)
        loads[0], loads[partner] = 1 - sign, 1 + sign
        self.sign = sign
        self.law = duet.ExponentialRepair(loads, *graph)
        self.law.hands[:] = np.eye(5)[4]
        self.ticks = np.zeros(len(loads), int)

    def edge(self, u, v, bit, kind="load"):
        index = self.law.mesh.pair.tolist().index(sorted((u, v)))
        return duet.Opportunity(kind, index, int(bit))

    def take(self, event, outcome, readers=0):
        homes = self.law.actors(event)
        # Retain one native outcome with positive probability for each meter.
        answers = ["ready"] * len(homes) + [3] * readers + [4] * readers
        row, reports = self.law.compare(event, recorded_choices=[dict(answer=a) for a in answers])
        assert row["outcome"] == outcome
        for report in reports:
            answer = report["answer"]
            if report["kind"] == "readiness":
                self.ticks[report["home"]] += 1
                i = 0
            else:
                i = duet.LEVELS.index(answer) if report["kind"] == "work" else answer
            assert report["probabilities"][i] > 1e-6
        debit2 = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
        assert debit2 % 2 == 0
        return debit2 // 2, reports

    def follow(self, path, cancel=False):
        work = []
        for u, v in zip(path, path[1:]):
            assert self.law.load[u] == 1 - self.sign
            strict = cancel and v == path[-1]
            event = self.edge(u, v, (u < v) == (self.sign > 0))
            cost, _ = self.take(event, "strict" if strict else "odd", 2 if strict else 1)
            assert self.law.load[u] == 1
            work.append(cost)
        return work

    def contrast(self):
        return int(max(abs(self.law.cycles.T @ self.law.electric)))


def probe(graph, sign, path):
    run = History(graph, sign)
    assert run.follow(path) == [1] * (len(path) - 1)
    assert run.contrast() == 2
    # Match budgets and ready ticks at both ends with free comparisons.
    if path == LONG:
        transfers = [(11, 12), (11, 12), (14, 13)]
    else:
        transfers = [(11, 12), (12, 11), (14, 13), (13, 14)]
        run.take(run.edge(13, 14, 0), "quiet")
    for u, v in transfers:
        run.take(run.edge(u, v, u > v, "reserve"), "transferred")
    hold = run.edge(12, 13, sign < 0)
    run.take(hold, "odd")
    assert run.ticks[[12, 13]].tolist() == [4, 4]
    start = run.law.snapshot(hold)
    assert start["load"] == [1 - sign, 1]
    assert start["reserve2"] == [34, 38]
    assert start["electric"] == [-sign if path == LONG else 0]

    # First subsequent question of both participants. Competing touches count as misses.
    move = run.edge(12, 13, sign > 0)
    cost, reports = run.take(move, "odd", 1)
    assert cost == (-1 if path == LONG else 1)
    load, face, reserve = duet.OFFER_WEIGHTS
    union = (load + reserve) * 5 / 30 + face * 4 / 12
    joint = (load / 60) / union * np.prod([r["probabilities"][0] for r in reports[:2]])
    assert abs(joint - 0.052 * exp(-duet.BETA * (36 - 2 * duet.GAMMA))) < 1e-12

    # Any next question of 13 gives the same readiness probability.
    _, replies = run.take(run.edge(13, 14, sign < 0), "odd")
    ready = replies[0]["probabilities"][0]
    assert abs(ready - exp(-duet.BETA * (17 - cost / 2 - duet.GAMMA))) < 1e-12
    return dict(
        path=path,
        hold=start,
        joint_hit=round(float(joint), 12),
        outward_debit=cost,
        next_ready_13_given_hit=round(ready, 12),
    )


def cancel_pair(graph, sign, path, release=False):
    run = History(graph, sign, partner=path[-1])
    work = run.follow(path, cancel=True)
    assert np.all(run.law.load == 1)
    assert work == [1] * (len(path) - 2) + [-1]
    contrast = run.contrast()
    if release:
        assert contrast == 4
        debit, _ = run.take(duet.Opportunity("face", 5, 0), "released")
        assert debit == -3
        work.append(debit)
    assert run.contrast() <= 2
    assert 2 + sum(work) == int(run.law.electric @ run.law.electric)
    return dict(
        path=path,
        debits=work,
        peak_after_strict=contrast,
        final_peak=run.contrast(),
        residual_cost=2 + sum(work),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    distance, fractional = real_flow(graph)
    radial = [0, 1, 2, 9, 18, 9, 2, 1, 0]
    separation = distance[6, radial].tolist()
    assert distance[6, [12, 13]].tolist() == [3, 4]
    assert distance[0, 12] == 4
    tests = []
    for sign in (1, -1):
        run = History(graph, sign)
        work = run.follow(radial)
        assert work == np.diff(separation).tolist() == [1] * 4 + [-1] * 4
        assert np.all(run.law.reserve2 == duet.INITIAL2) and not run.law.electric.any()
        controls = [probe(graph, sign, path) for path in (SHORT, LONG)]
        static = [cancel_pair(graph, sign, path) for path in (SHORT, LONG, [0, 6])]
        static.append(cancel_pair(graph, sign, [0, 1, 5, 15, 6], release=True))
        tests.append(
            dict(
                opening_load_0=1 - sign,
                radial_debits=work,
                same_contact=controls,
                after_cancellation=static,
            )
        )
    return dict(
        opening_reserve2=duet.INITIAL2,
        path=radial,
        separation=separation,
        real_minimum_by_displacement=fractional,
        tests=tests,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet field comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
