"""Check exact reserve comparisons with real-valued alternatives to whole loads."""

from fractions import Fraction as F
from pathlib import Path
import json

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
ARMS = ((0, 1, 5, 19), (0, 4, 7, 17))
PROBES = (2, 3)


def price(q, t, edge, amount):
    """Send amount (positive along this edge). Exchange the two reserves."""
    work = (edge + amount) ** 2 - edge**2
    return (q - amount) ** 2 - t**2 + work / 2, (t + amount) ** 2 - q**2 + work / 2


class Account:
    """Counterfactual price model. Every entry is an exact rational in these tests."""

    def __init__(self, sign, probe, mesh, denominator):
        self.edges = {tuple(e): F(0) for e in mesh.pair.tolist()}
        self.q = [F(0)] * 20
        self.q[0] = F(sign)
        for i in PROBES:
            self.q[i] = F(probe)
        self.prices = [F(19)] * 20
        self.grid = denominator
        self.total = self.energy()
        self.log = []

    def energy(self):
        return sum(self.prices) + sum(x**2 for x in self.q) + sum(e**2 for e in self.edges.values())

    def move(self, i, j, amount):
        key = tuple(sorted((i, j)))
        direction = 1 if i < j else -1
        left, right = price(self.q[i], self.q[j], direction * self.edges[key], F(amount))
        x, y = self.prices[j] - left, self.prices[i] - right
        assert min(x, y) >= 3
        if (self.grid * x).denominator != 1 or (self.grid * y).denominator != 1:
            raise ValueError(f"prices {x}, {y} cannot both be paid")
        self.prices[i], self.prices[j] = x, y
        self.q[i] -= amount
        self.q[j] += amount
        self.edges[key] += direction * amount
        self.log.append((i, j, amount))
        assert self.energy() == self.total
        return left + right

    def reverse(self):
        for i, j, amount in self.log[::-1]:
            self.move(j, i, amount)
        assert self.prices == [F(19)] * 20 and not any(self.edges.values())


def run(graph, source, probe, fraction):
    """Read two gates and reverse the test on the same trial."""
    enlarged = fraction == F(1, 2)
    account = Account(source, probe, graph[0], 8 if enlarged else 2)
    initial = account.q.copy()
    sim = None
    if not enlarged:
        sim = d.ExponentialRepair(np.array([1 + int(x) for x in initial]), *graph)
        sim.hands[:] = np.eye(5)[4]

    def move(i, j, amount):
        cost = account.move(i, j, amount)
        if sim is None:
            return cost
        op = event(sim, sorted((i, j)), int((j < i) == (amount > 0)))
        row, _ = sim.compare(op, Branch([0, 0]))
        assert row["outcome"] == "odd"
        measured = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
        assert measured == 2 * cost
        for home, value in zip(sim.actors(op), row["after"]["reserve2"], strict=True):
            assert value == 2 * account.prices[home]
        return F(measured, 2)

    for arm, part in zip(ARMS, (fraction, 1 - fraction), strict=True):
        if part:
            for i, j in zip(arm, arm[1:]):
                move(i, j, part * source)
    deposit = [account.q[arm[-1]] for arm in ARMS]
    assert deposit == [source * fraction, source * (1 - fraction)]
    prices = [account.prices[h] for h in (1, 4)]
    for k, arm in zip(PROBES, ARMS, strict=True):
        assert move(k, arm[1], probe) == 1
    readings = [move(arm[1], arm[2], probe) for arm in ARMS]
    assert readings == [1 + 2 * probe * q for q in deposit]
    assert sum(readings) == 2 + 2 * source * probe
    if sim is not None:
        for i, j, amount in account.log[::-1]:
            move(j, i, amount)
        assert np.all(sim.reserve2 == 38) and not np.any(sim.electric)
    else:
        account.reverse()
    assert account.q == initial and not any(account.edges.values())
    assert account.prices == [F(19)] * 20
    return dict(
        source=source,
        probe=probe,
        share=str(fraction),
        price_grid=account.grid,
        incoming_prices=list(map(str, prices)),
        costs=list(map(int, readings)),
        recovered=[str((w - 1) / (2 * probe)) for w in readings],
    )


def collect():
    graph = d.graph()
    blocked = Account(1, 1, graph[0], 2)
    try:
        blocked.move(0, 1, F(1, 2))
    except ValueError as error:
        control = str(error)
    else:
        raise AssertionError("fixed grid admitted the direct split")

    # From opposite unit deviations the enlarged rule permits a third.
    fractions = Account(1, 0, graph[0], 2)
    fractions.q[1] = F(-1)
    fractions.total = fractions.energy()
    assert fractions.move(0, 1, F(1, 3)) == -1
    assert fractions.q[0] == F(2, 3) and fractions.q[1] == F(-2, 3)
    # A unit change of two fractional loads can hide a fractional edge cost.
    edge = fractions.edges[(0, 1)]
    edge_cost = (edge + 1) ** 2 - edge**2
    total = fractions.move(0, 1, F(1))
    assert total == 1 and edge_cost == F(5, 3)
    fractions.reverse()
    return dict(
        rejected=control,
        residual=["2/3", "-2/3"],
        mixed_bill=dict(total=str(total), edge=str(edge_cost)),
        trials=[
            run(graph, s, t, x)
            for s in (1, -1)
            for t in (1, -1)
            for x in (F(1), F(0), F(1, 2))
        ],
    )


def verify():
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
