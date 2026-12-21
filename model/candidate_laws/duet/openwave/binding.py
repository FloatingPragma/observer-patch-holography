"""Local breakup detector and late placement bounds for a free three-half preparation."""

from collections import Counter, deque
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import comb, exp
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..receipts import same
from .row_04.persistence import gap_check

RECEIPT = Path(__file__).with_suffix(".json")
FACE = (0, 1, 2, 3, 4)


def native(graph):
    law = d.ExponentialRepair(np.ones(20, int), *graph)
    law.hands[:] = np.eye(5)[4]
    law.reserve2[:] = 6
    law.reserve2[:3] = 7
    law.energy2 = law.total()
    at = law.face_homes.index(FACE)
    index = law.mesh.pair.tolist().index([1, 5])
    paid, replies = law.compare(
        d.Opportunity("reserve", index, 0), recorded_choices=[dict(answer="ready")] * 2
    )
    assert paid["outcome"] == "transferred" and law.total() == 123
    assert min(r["probabilities"][0] for r in replies) > 0
    for w in ("wait", "ready"):
        row, replies = law.compare(d.Opportunity("face", at, 0), recorded_choices=[dict(answer=w)] * 5)
        assert row["before"]["reserve2"] == [7, 6, 7, 6, 6]
        assert all(min(r["probabilities"]) > 0 for r in replies)
        assert row["before"] == row["after"]
    return row["before"]["reserve2"]


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    incidence = graph[1]
    assert gap_check(incidence @ incidence.T) > 0
    assert d.MINIMUM2 == 6 and d.BETA == 1 / 16 and d.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    edges = graph[0].pair.tolist()
    neighbours = [{b for edge in edges if i in edge for b in edge if b != i} for i in range(20)]
    assert all(len(a) == 3 for a in neighbours)
    assert not any(neighbours[i] & neighbours[j] for i, j in edges)
    p = exp(-d.BETA * (3 - d.GAMMA))
    z = exp(-d.BETA / 2)
    assert p**2 * z**3 > 5 / 6
    states = list(combinations_with_replacement(range(20), 3))
    exits = {}
    inside = Counter()
    signals = 0
    controls = 0
    connected = 0
    for state in states:
        counts = Counter(state)
        support = set(state)
        visible = [v for v in state if v in FACE]
        inside[len(visible)] += 1
        signal = (
            len(visible) == 2 and visible[0] != visible[1] and visible[1] not in neighbours[visible[0]]
        )
        linked = any(support <= neighbours[i] | {i} for i in support)
        assert not (signal and linked)
        connected += linked
        signals += signal
        controls += signal * (6 if len(support) == 3 else 3 if len(support) == 2 else 1)
        exits[state] = {}
        for i in support:
            for j in neighbours[i]:
                shifted = list(state)
                shifted.remove(i)
                shifted.append(j)
                target = tuple(sorted(shifted))
                # The exponent determines the rate exactly for fixed p, z.
                exits[state][target] = counts[i] + counts[j]
    assert all(exits[t][s] == n for s, row in exits.items() for t, n in row.items())
    seen = {(0, 1, 2)}
    todo = deque(seen)
    while todo:
        for t in exits[todo.popleft()]:
            if t not in seen:
                seen.add(t)
                todo.append(t)
    assert len(seen) == len(states) == comb(22, 3)
    assert signals == 75 and controls == 450
    assert all(inside[k] == comb(4 + k, k) * comb(17 - k, 3 - k) for k in range(4))
    assert Counter(exits[(0, 1, 2)].values()) == {1: 5, 2: 4}
    assert Counter(exits[(0, 2, 5)].values()) == {1: 9}
    h = 600 * d.OFFER_WEIGHTS[1] / 12
    lower = p**2 * z / (h + p**2 * (5 * z + 4 * z**2)) * h / (h + 9 * p**2 * z)
    # See BINDING.md for the comparison with the labelled product walk.
    gap = Fraction(5, 6) * Fraction(3, 4) / 6
    contraction = 1 / (1 + gap / Fraction(25, 2))
    assert contraction == Fraction(120, 121)
    assert 20 * contraction**4096 < Fraction(1, 10**12)
    return dict(
        first_visible_example=native(graph),
        first_signal_lower=round(lower, 12) - 1e-12,
        placements=len(states),
        connected_placements=connected,
        face_multiplicities=[inside[i] for i in range(4)],
        loose=str(Fraction(signals, len(states))),
        independent=str(Fraction(controls, 20**3)),
        connected_signal=0,
        probe=4096,
        absolute_error_upper=1e-12,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Three-half comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
