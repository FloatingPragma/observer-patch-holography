"""Recover the seam cost exponent from neutral replies, then predict a third lap."""

from copy import deepcopy
from itertools import pairwise
from math import cos, exp, log, log2, pi

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import bill, relative


def sensitivity(one, two, error=0.001):
    """Worst-case envelopes if each marginal ready probability shifts by at most error."""

    def interval(x, y):
        assert 0 < y - error < y + error < x - error < x + error < 1
        return [log((x + d) / (y - d)) / 5 for d in (-error, error)]

    a, b = one[:2]
    c, d, e = two
    low, high = interval(a, b)
    total = interval(c, e)
    last = interval(d, e)
    p = [log2(total[0] / high), log2(total[1] / low)]
    assert 1 < p[0] and 0 < last[0] / high < 1 < last[1] / low
    v_min = 1 / (2 - (last[0] / high) ** (1 / p[0]))
    v_max = 1 / (2 - (last[1] / low) ** (1 / (p[0] - 1)))
    assert 0.75 < v_min < 1 < v_max
    return dict(
        error=error,
        exponent=p,
        increment=[v_min, v_max],
        scale=[low / v_max ** p[1], high / (v_min ** p[1] - (1 - v_min) ** p[0])],
    )


def infer(one, two):
    """Only five next-question probabilities, with no supplied charge or price slope."""
    a, b = one[:2]
    c, d, e = two
    assert a > b > 0 and c > d > e > 0
    first, total, last = log(a / b) / 5, log(c / e) / 5, log(d / e) / 5
    exponent = log2(total / first)
    relative.close(exponent, 2)
    # Only on the identified square branch is this a linear fractional inverse.
    ratio = last / first
    increment = (3 - ratio) / (4 - 2 * ratio)
    relative.close(increment, 1)
    return dict(
        exponent=exponent,
        increment=increment,
        scale=first / (2 * increment - 1),
        bounds=sensitivity(one, two),
    )


def single_circuit(graph, laps, sign):
    """Keep only the 14–13 pair. Supply enough reserve at 14 for three laps."""
    loads = np.ones(20, int)
    loads[14] += sign
    loads[13] -= sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[14] = 56  # Funds the polynomial control's extra five halves too.
    sim.energy2 = sim.total()
    sim.check()
    for _ in range(laps):
        for h, j in pairwise(bill.CIRCUITS[1]):
            bit = int((h > j) != (sign < 0))
            op = event(sim, sorted((h, j)), bit)
            rec, _ = sim.compare(op, Branch([0, 0, 0, 4]))
            assert rec["outcome"] == "odd" and sim.load[j] == 1 + sign
    rec, _ = sim.compare(event(sim, (13, 14), 0), Branch([0, 0, 0, 0, 4, 4]))
    assert rec["outcome"] == "strict" and np.all(sim.load == 1)
    op = law.Opportunity("face", 9, sim.face_homes[9].index(15))
    rates = [float(bill.observed(deepcopy(sim), 15))]
    for i in range(laps + 1):
        rec, _ = sim.compare(op, Branch([0] * 5))
        assert rec["outcome"] == ("released" if i < laps else "stable")
        rates.append(float(bill.observed(deepcopy(sim), 15)))
    return rates


def verify(rows=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if rows is None:
        rows = relative.verify()
    first = rows[0]
    one = first["one_lap"]["panels"][0]["neutral"]
    two = first["panels"][0]["neutral"]
    result = infer(one, two)
    for row in rows:
        for panel in (0, 1):
            for ref, source in ((one, row["one_lap"]), (two, row)):
                for p, q in zip(ref, source["panels"][panel]["neutral"], strict=True):
                    relative.close(p, q)

    scale = result["scale"]
    graph = law.graph()
    for laps in (1, 2, 3):
        for sign in (1, -1):
            rates = single_circuit(graph, laps, sign)
            if laps < 3:
                ref = one if laps == 1 else two
                for p, q in zip(ref, rates[: len(ref)], strict=True):
                    relative.close(p, q)
            for i, actual in enumerate(rates):
                spent = laps**2 - max(laps - i, 0) ** 2
                relative.close(rates[0] * exp(-5 * scale * spent), actual)
            if laps == 3:
                if sign == 1:
                    result["third"] = rates
                else:
                    for p, q in zip(rates, result["third"], strict=True):
                        relative.close(p, q)

    def rival(x):
        y = x * x
        return y + y * (y - 1) * (y - 4) / 360

    assert [rival(x) for x in range(4)] == [0, 1, 4, 10]
    rates = result["third"]
    result["rival"] = rates[0] * exp(-5 * scale * (rival(3) - rival(2)))
    assert rates[1] - result["rival"] > 0.029

    def indistinguishable(x):
        return x**2 + (1 - cos(2 * pi * x)) / (4 * pi**2)

    assert all(indistinguishable(x) == x**2 for x in range(-3, 4))
    result["alternative_half"] = indistinguishable(0.5)
    assert result["alternative_half"] > 0.30
    return result


if __name__ == "__main__":
    print(verify())
