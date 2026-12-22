"""Native matched releases and a direct return of the same sign on Duet."""

from copy import deepcopy
from itertools import pairwise
from math import prod
from functools import lru_cache

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.energy_clock import prepare
from model.candidate_laws.duet.openwave.radar import volume, width
from model.candidate_laws.duet.quantum.instrument import Branch, event

A, B = prepare.A, prepare.B
FACE = [0, 1, 2, 3, 4, 0]


def opening(labels, loads):
    sim = law.ExponentialRepair(loads, *prepare.graph())
    sim.hands[:] = volume.BASIS[4]
    sim.reserve2[:] = labels
    sim.energy2 = sim.total()
    sim.check()
    return sim


def crossed(sim, a, b, key=(0, 0, 2, 4)):
    """Move the only surviving sign. Weigh this edge from the two reserves."""
    sign = int(sim.load[a] - 1)
    assert abs(sign) == 1 and sim.load[b] == 1
    op = event(sim, sorted((a, b)), int((a < b) == (sign < 0)))
    row, answers = sim.compare(op, Branch(key))
    assert row["outcome"] == "odd" and sim.load[b] == 1 + sign and sim.load[a] == 1
    chance = prod(r["probabilities"][k] for r, k in zip(answers, key, strict=True))
    assert chance > 0
    debit = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
    assert debit % 2 == 0
    return int(debit // 2), chance * width.SLOTS[op] / 1200


@lru_cache(None)
def prepared(r, e, t):
    assert e in (-1, 0, 1) and t in (-1, 1) and 7 <= r <= 12
    labels = np.full(20, 7)
    labels[[0, 1, 6]] = [r - 1, r - 1, r + 1]
    # Compensate all three changes at an untouched home before release.
    labels[16] = 16 + 3 * (9 - r)
    assert 16 not in prepare.ACTIVE and int(labels.sum()) == 154
    loads = np.ones(20, int)
    writer = A if e else B
    loads[list(writer)] = [2, 0] if e < 0 else [0, 2]
    loads[6] += t
    sim = opening(labels, loads)
    assert sim.total() == 160
    chance = 1.0

    def ask(a, b, kind, key, expected):
        nonlocal chance
        what, w, _ = volume.operate(sim, a, b, kind, key)
        assert what == expected
        chance *= w * width.SLOTS[event(sim, sorted((a, b)), int(a > b), kind)] / 1200

    initial = sum(sim.reserve2[:2])
    loads_before = sum((sim.load[:2] - 1) ** 2)
    ask(*writer, "load", (0, 0, 2, 2, 4, 4), "strict")
    ask(*(B if e else A), "load", (0, 0), "quiet")
    # Only the strict reply removes the two loads at A. Price the remainder.
    source = int(
        loads_before
        - sum((sim.load[:2] - 1) ** 2)
        - (sum(sim.reserve2[:2]) - initial) / 2
    )
    assert source == e * e
    for path in prepare.PATHS:
        for i, j in pairwise(path if e else path[::-1]):
            if e:
                ask(i, j, "reserve", (0, 1), "waiting")
                ask(i, j, "reserve", (1, 0), "waiting")
            else:
                ask(i, j, "reserve", (0, 0), "transferred")
                ask(i, j, "reserve", (1, 1), "waiting")
    cost, w = crossed(sim, 6, 0)
    assert cost == 1 and list(sim.reserve2[:2]) == [r, r]
    cost, p = crossed(sim, 0, 1)
    chance *= w * p
    assert chance > 0 and cost == 1 - 2 * t * e
    assert list(sim.reserve2[:2]) == [r - cost] * 2
    assert np.all(sim.reserve2[[2, 5]] == 7)
    assert sim.load[1] == 1 + t and np.count_nonzero(sim.load != 1) == 1
    volume.close(sim.hands[:, :3], 0)
    sim.check()
    return sim, dict(source=source, bill=cost, word=chance)


def start(r, e, t):
    return deepcopy(prepared(r, e, t)[0])


def before_crossing(r, n, direction, t, tag=4):
    assert direction in (1, -1) and t in (1, -1)
    loads = np.ones(20, int)
    loads[0] += t
    sim = opening(np.full(20, r), loads)
    chance = 1.0
    path = FACE if direction == 1 else FACE[::-1]
    bills = []
    for turn in range(n):
        for i, j in pairwise(path):
            last = tag if i == 1 and turn == n - 1 else 4
            cost, w = crossed(sim, i, j, (0, 0, 2, last))
            if {i, j} == {0, 1}:
                bills.append(cost)
            chance *= w
    assert bills == [2 * k + 1 for k in range(n)]
    return sim, bills, chance


def winding(r, n, direction, t):
    sim, bills, chance = before_crossing(r, n, direction, t)
    cost, p = crossed(sim, 0, 1)
    chance *= p
    assert cost == 1 + 2 * direction * n and chance > 0
    volume.close(sim.hands[:, :3], 0)
    sim.check()
    return sim, dict(source=sum(bills), bill=cost, word=chance)
