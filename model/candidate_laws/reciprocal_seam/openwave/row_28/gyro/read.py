"""Two proper lap times and an unwrapped orientation. Test a transported colour marker."""

import argparse
import json
from fractions import Fraction as Q
from itertools import pairwise
from math import isqrt
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_28.action_area.patch import (
    read as patch,
)

gate = patch.gate
HERE = Path(__file__).resolve().parent


def infer(first, second):
    """Inputs are (proper duration, signed turn count) at one and the same radius."""
    (t, w), (s, v) = first, second
    if not 0 < t < s or min(w, v) < 0:
        raise ValueError("one orientation, fast lap first")
    x, y = Q(1, t**2), Q(1, s**2)
    b = Q(w**2 - v**2, x - y)
    a = v**2 - b * y
    if not (a >= 1 and b > 0):
        raise ValueError(
            "not a regular positive-radius static circuit at nonnegative curvature"
        )
    return dict(
        intercept=str(a),
        slope=str(b),
        lapse_squared=str(1 / a),
        perimeter_squared=str(b / a),
        lambda_over_12_pi_squared=str((a - 1) / b),
    )


def next_delay(first, second):
    """Return a finite period multiplier excluding the proposed two unwrapped turns."""
    q = infer((1, first), (2, second))
    a, b = Q(q["intercept"]), Q(q["slope"])
    above = (isqrt(a.numerator // a.denominator) + 1) ** 2
    limit = b / (above - a)
    n = max(3, 1 + isqrt(limit.numerator // limit.denominator))
    y = a + b / n**2
    assert (isqrt(above) - 1) ** 2 < y < above
    return dict(
        fast=first, slow=second, prediction=q, wait_factor=n, turns_squared=str(y)
    )


def launch(graph, route, stock):
    hand = route[0]
    held = gate.support(graph, hand, route[1:-1])
    assert len(held) == 3
    tree = nx.Graph(pairwise(route[:-1]))
    tree.add_edges_from(
        nx.bfs_edges(graph.subgraph([hand, *held]), hand, sort_neighbors=sorted)
    )
    labels = dict.fromkeys(tree, 0)
    labels.update(zip(held, [2, 3, 5], strict=True))
    labels[hand] = stock
    field = gate.fields(tree, labels)
    field[tuple(sorted(route[-2:]))] = 0
    assert not any(field[tuple(sorted(e))] for e in pairwise(route))
    start = labels.copy()
    moves = []
    for a, b in pairwise(route):
        assert labels[a] == stock and labels[b] == 0
        c = gate.swap_term(labels[a], labels[b])
        assert c.collar is None and c.amplitude == 1 and c.flux == -1
        moves.append([a, b, c.flux])
        labels[a], labels[b] = c.left, c.right
    assert labels == start
    return held, moves, labels[hand]


def analyzer(x, y):
    """Probabilities of the basis and positive diagonal on a real two-colour input."""
    n = x * x + y * y
    return [str(Q(x * x, n)), str(Q((x + y) ** 2, 2 * n))]


def project(basis, x, y, control=0):
    """Collect both amplitudes in the measured output basis, then optionally turn it."""
    target = {1: 0, 2: 0}
    for j, amplitude in zip(basis, [x, y], strict=True):
        target[j] += amplitude
    a, b = target[1], target[2]
    return analyzer(a - control * b, b + control * a)


def record(root=None):
    graph, rows, cols, counts, manifests = patch.act.geometry(root)
    patch.act.certify(rows, cols, counts, [1, 2, 5, 15])
    route = patch.ring(cols[15])
    assert route[0] == 1597150344
    traces = []
    for order in (route, route[::-1]):
        held, steps, c1 = launch(graph, order, 1)
        other, same, c2 = launch(graph, order, 2)
        assert (held, steps) == (other, same)
        basis = [c1, c2]
        traces.append(
            dict(
                held=held,
                path=steps,
                basis=basis,
                marker=dict(
                    initial=analyzer(1, 0),
                    returned=project(basis, 1, 0),
                    diagonal=analyzer(1, 1),
                    diagonal_returned=project(basis, 1, 1),
                    quarter_turn=project(basis, 1, 0, 1),
                    opposite_quarter=project(basis, 1, 0, -1),
                ),
            )
        )
    return dict(
        release="20261203-electric-seams-v1",
        manifests=manifests,
        survey_sha256=patch.act.survey.digest(patch.act.survey.HERE / "ports.json"),
        reference=patch.act.HOME,
        loop=15,
        home=route[0],
        traces=traces,
        aliases=[next_delay(3, 2), next_delay(4, 3)],
        calibration=infer((3, Q(5, 2)), (8, Q(5, 3))),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
