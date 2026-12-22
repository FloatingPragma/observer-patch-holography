"""First contact bounds and short witnesses against a constant duration per tick."""

from math import exp

import numpy as np

from model.candidate_laws.duet import candidate as duet
from model.candidate_laws.duet.quantum.instrument import event

from . import candidate, phase


def source_bounds():
    """Bounds with any joint law preserving the two one-home rates."""
    gamma = (3 + 5**0.5) / 2
    low, high = (exp((gamma - q) / 16) for q in (3.5, 4.5))
    return max(0, 2 * low - 1), min(low, high)


def opening(law, graph, sign):
    sim = law([1 + sign] + [1] * 19, *graph)
    sim.reserve2.fill(7)
    sim.reserve2[6] = 9
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.check()
    return sim


def toward(law, graph, sign, peer):
    """Sum branches giving a transfer on the first shared moving comparison."""
    sim = opening(law, graph, sign)
    op = event(sim, (0, peer), int(sign < 0))
    left, right = sim.actors(op)
    assert (left, right) == (0, peer)
    weight = 1.0
    if law is candidate.SharedRepair:
        mask = dict(candidate.masks([int(sim.reserve2[h]) - 6 for h in (0, peer)]))
        weight = mask[(True, True)]
    # Any other gate pattern precludes a move. Receiving tags sum to one.
    row, replies = sim.compare(op, phase.Selected((0, 0)))
    assert row["after"]["load"] == [1, 1 + sign]
    return weight * replies[0]["probabilities"][0] * replies[1]["probabilities"][0]


def trip(law, graph, sign, length):
    """Trace one positive branch of departure, stable faces and refund."""
    sim = opening(law, graph, sign)
    face = next(
        j for j, homes in enumerate(sim.face_homes) if 6 in homes and 0 not in homes
    )
    depart = event(sim, (0, 6), int(sign < 0))
    pause = duet.Opportunity("face", face, 0)
    refund = event(sim, (0, 6), int(sign > 0))
    answer = []
    for op in [depart] + [pause] * length + [refund]:
        row, replies = sim.compare(op, phase.Selected([0] * len(sim.actors(op))))
        assert all(r["answer"] == "ready" for r in replies if r["kind"] == "readiness")
        answer.append((sim.actors(op), row))
    assert answer[0][1]["after"]["load"] == [1, 1 + sign]
    assert all(row["outcome"] == "stable" for _, row in answer[1:-1])
    assert answer[-1][1]["after"] == answer[0][1]["before"]
    return tuple(sum(h in homes for homes, _ in answer[1:]) for h in (0, 6))
