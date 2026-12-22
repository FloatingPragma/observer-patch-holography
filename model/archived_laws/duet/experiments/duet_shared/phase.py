"""Infer a slowed refund fringe from the base fringe and a separate tick rate."""

from copy import deepcopy
from math import comb, exp

import numpy as np

from model.candidate_laws.duet import candidate as duet
from model.candidate_laws.duet.quantum.instrument import Branch, event

from . import candidate


class Selected(Branch):
    """Choose positive branches to sum. This is a calculation on the instrument."""

    def __init__(self, answers, draw=0.0):
        super().__init__(answers)
        self.draw = draw

    def random(self):
        return self.draw


def launch(graph, sign, n):
    loads = np.ones(20, int)
    loads[[0, 13]] = [1 + sign, 1 - sign]
    sim = candidate.SharedRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[[0, 6]] += n + 1
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.energy2 = sim.total()
    # The recorded tag prepares the same doublet ray at 0 for each work outcome.
    op = event(sim, (0, 6), int(sign < 0))
    packet, tags = sim.compare(op, Selected((0, 0, 0, 4)))
    assert tags[-1]["home"] == 0 and tags[-1]["answer"] == 4
    assert packet["after"]["reserve2"] == [6 + n] * 2
    assert sim.load[6] == 1 + sign
    face = next(j for j, homes in enumerate(sim.face_homes) if {0, 6}.issubset(homes))
    return sim, duet.Opportunity("face", face, 0), op


def one_answer(sim, face, active, ready, a):
    """Read one branch at 6. The three other homes and 0 are marginalized."""
    i = sim.actors(face).index(6)
    if active:
        word = [0] * 5
        word[i] = int(not ready)
        branch = Selected(word)
    else:
        word = [int(h in (0, 6)) for h in sim.actors(face)]
        branch = Selected(word, (1 + a) / 2)
    row, readouts = sim.compare(face, branch)
    assert row["before"] == row["after"]
    assert readouts[i]["admitted"] == active
    return (a if active else 1 - a) * readouts[i]["probabilities"][word[i]]


def refund(sim, edge, a):
    """Hold, then move. Include the two contact admission probabilities."""
    weight = 1.0
    for bit in (edge.choice, 1 - edge.choice):
        row, answers = sim.compare(event(sim, (0, 6), bit), Selected((0, 0)))
        assert row["outcome"] == "odd"
        weight *= a * answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
    assert sim.load[6] == 1 and not sim.electric.any()
    return weight


def panel(graph, sign, n, limit=6):
    sim, face, edge = launch(graph, sign, n)
    a = candidate.chance(n)
    _, answers = deepcopy(sim).compare(face, Selected([0] * 5))
    clock = a * answers[sim.actors(face).index(0)]["probabilities"][0]
    # The three branches at 6 are diagonal. All orders at the same
    # multiplicities give the same unnormalized contribution.
    totals = []
    for length in range(limit + 1):
        mass = prob = 0.0
        for active in range(0 if n else length, length + 1):
            for ticks in range(active + 1):
                copy = deepcopy(sim)
                w = comb(length, active) * comb(active, ticks)
                for i in range(length):
                    w *= one_answer(copy, face, i < active, i < ticks, a)
                mass += w
                prob += w * refund(copy, edge, a)
        assert abs(mass - 1) < 1e-12
        totals.append(prob)
    return clock, np.array(totals)


def forecast(base, ratio):
    """Predict all shifted responses without feeding in any shifted refunds."""
    return np.array(
        [
            ratio**2
            * sum(
                comb(k, j) * ratio**j * (1 - ratio) ** (k - j) * base[j]
                for j in range(k + 1)
            )
            for k in range(len(base))
        ]
    )


def pole(refunds):
    """Recover the complex multiplier up to conjugation from five probabilities."""
    d = np.diff(refunds[:5])
    x, y = np.linalg.solve([[d[0], d[1]], [d[1], d[2]]], d[2:4])
    if not -x > (y / 2) ** 2:
        raise ValueError("The record does not resolve a complex pair")
    return complex(y / 2, np.sqrt(-x - (y / 2) ** 2))


if __name__ == "__main__":
    graph = duet.graph()
    for sign in (-1, 1):
        ref, base = panel(graph, sign, 0)
        for n in (1, 12, 32):
            clock, held = panel(graph, sign, n)
            a = clock / ref
            print(
                sign,
                n,
                a,
                held[6],
                max(abs(held - forecast(base, a))),
                np.angle(pole(held)) / np.angle(pole(base)),
            )
