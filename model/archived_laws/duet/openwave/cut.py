"""Signed cut readings and reserve thresholds for one vacancy and one double."""

from collections import deque
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from .row_04.persistence import gap_check

RECEIPT = Path(__file__).with_suffix(".json")
RIM = (0, 4)


def compare(law, op):
    actors = law.actors(op)
    trial = Branch([0] * len(actors))
    row, reports = law.compare(op, trial)
    assert all(r["answer"] == "ready" for r in reports[: len(actors)])
    return row


def move(law, i, j):
    """Keep the offered choice that transfers the signed deviation from i to j."""
    pair = tuple(sorted((i, j)))
    a, b = law.load[list(pair)]
    assert law.load[i] != 1 and law.load[j] == 1
    bit = int(b > a)
    row = compare(law, event(law, pair, bit))
    assert row["outcome"] == "odd" and law.load[i] == 1 and law.load[j] != 1
    return row


def crossings(graph, sign):
    loads = np.ones(20, int)
    loads[:2] = [1 - sign, 1 + sign]
    law = d.ExponentialRepair(loads, *graph)
    ticks = [0] * 5
    ledger = []
    for i, j in [(0, 4), (1, 2), (4, 3), (2, 3)]:
        if (i, j) == (2, 3):
            row = compare(law, event(law, (2, 3), 0))
            assert row["outcome"] == ("strict" if sign else "quiet")
        elif sign:
            row = move(law, i, j)
        else:
            row = compare(law, event(law, tuple(sorted((i, j))), 0))
        ticks[i] += 1
        ticks[j] += 1
        e = row["after"]["electric"][0] - row["before"]["electric"][0]
        ledger.append(
            dict(
                pair=sorted((i, j)),
                ticks=[ticks[h] for h in sorted((i, j))],
                before=row["before"]["load"],
                after=row["after"]["load"],
                gain=e,
            )
        )
    assert np.all(law.load == 1)
    # Read all five incoming seams on the face that contains the transfers.
    face = law.face_homes.index((0, 1, 2, 3, 4))
    report = compare(law, d.Opportunity("face", face, 0))
    columns = law.face_edges[face]
    incidence = law.divergence[:, columns]
    incoming = incidence @ report["before"]["electric"]
    outgoing = incidence @ report["after"]["electric"]
    np.testing.assert_array_equal(incoming, 1 - loads)
    np.testing.assert_array_equal(outgoing, incoming)
    assert sum(int(incoming[i]) for i in RIM) == sign
    assert report["outcome"] == ("released" if sign else "stable")
    assert all(abs(law.cycles.T @ law.electric) <= 2)
    assert sum(x * x for x in report["after"]["electric"]) == abs(sign)
    return dict(
        opening=loads[:2].tolist(),
        events=ledger,
        final_ticks=[t + 1 for t in ticks],
        flux_before_and_after=incoming[:5].tolist(),
        face=report["outcome"],
    )


def threshold(graph):
    mesh, _, _ = graph
    paths = {0: [0]}
    todo = deque([0])
    while todo:
        h = todo.popleft()
        for edge in mesh.pair.tolist():
            if h in edge:
                v = sum(edge) - h
                if v not in paths:
                    paths[v] = paths[h] + [v]
                    todo.append(v)
    assert len(paths) == 20
    distance = np.array([len(paths[h]) - 1 for h in range(20)])
    assert max(distance) == 5
    assert np.all(abs(distance @ graph[1]) <= 1)
    counts = []
    for target, path in paths.items():
        if not target:
            continue
        for sign in (1, -1):
            loads = np.ones(20, int)
            loads[0], loads[target] = 1 - sign, 1 + sign
            law = d.ExponentialRepair(loads, *graph)
            law.reserve2[:] = 6
            # The travelling deviation carries its remaining budget.
            # Give each intermediate single one half for its own move.
            for i, j in zip(path[:-2], path[1:-1], strict=True):
                law.reserve2[0] += 1
                law.reserve2[j] += 1
            law.energy2 = law.total()
            assert law.energy2 - 124 == 2 * (len(path) - 2)
            for i, j in zip(path[:-2], path[1:-1], strict=True):
                move(law, i, j)
            assert np.all(law.reserve2 == 6)
            assert law.electric @ law.electric == len(path) - 2
            row = compare(law, event(law, tuple(sorted(path[-2:])), 0))
            assert row["outcome"] == "strict" and np.all(law.load == 1)
            counts.append(len(path) - 1)
    return {str(k): counts.count(k) for k in range(1, 6)}


def funded_limit(n, faces, changed_load_squared):
    # Stable face contrasts are at most 2. Both nonzero spectral
    # gaps exceed 3/4 by exact elimination on the two Gram matrices.
    ceiling = Fraction(4 * (changed_load_squared + 4 * faces), 3)
    maximum_field = (ceiling.numerator - 1) // ceiling.denominator
    maximum_step = 1 + 2 * isqrt(maximum_field)
    spare = n * (d.INITIAL2 - d.MINIMUM2) // 2 - maximum_field
    assert spare >= maximum_step
    return dict(field_cost_upper=maximum_field, spare_lower=spare, one_step_upper=maximum_step)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    _, incidence, cycles = graph
    # Incidence and cycle row spaces exhaust the 30 edges.
    primal, dual = incidence @ incidence.T, cycles.T @ cycles
    assert not np.any(incidence @ cycles)
    # The stored face orientations are local. Flip whole columns to orient
    # neighbouring boundaries oppositely on their one common edge.
    signs = np.zeros(len(dual), int)
    signs[0] = 1
    todo = [0]
    while todo:
        i = todo.pop()
        for j in np.flatnonzero(dual[i]):
            if i != j and not signs[j]:
                signs[j] = -signs[i] * dual[i, j]
                todo.append(j)
    assert np.all(abs(signs) == 1)
    dual = signs[:, None] * dual * signs[None, :]
    assert not np.any(primal.sum(axis=0)) and not np.any(dual.sum(axis=0))
    assert primal.shape[0] + dual.shape[0] - 2 == incidence.shape[1]
    gaps = [str(gap_check(m)) for m in (primal, dual)]
    limits = {
        label: funded_limit(len(primal), len(dual), cost)
        for label, cost in [("one_pair", 8), ("balanced", 4 * len(primal))]
    }
    assert d.MINIMUM2 == 6 and d.INITIAL2 == 38 and np.all(np.diag(dual) == 5)
    for a in (0, 2):
        for bit in range(2):
            loads = np.ones(20, int)
            loads[:2] = a
            law = d.ExponentialRepair(loads, *graph)
            row = compare(law, event(law, (0, 1), bit))
            assert row["outcome"] == "quiet" and row["after"] == row["before"]
    return dict(
        cuts=[crossings(graph, s) for s in (1, -1, 0)],
        same_sign_controls=4,
        paths_at_minimum=threshold(graph),
        minimum_pivots=gaps,
        funded_limits=limits,
    )


def verify():
    out = collect()
    if not same(out, json.loads(RECEIPT.read_text())):
        raise ValueError("Signed cut comparison changed")
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
