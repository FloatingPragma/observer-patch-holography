"""A free DE transfer with opposite changes of the conserved field reading."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ...dynamics import RATE, Sector
from . import blind_gap, pulse_gap

OUT = Path(__file__).with_suffix(".json")
DE = (1597177739, 1597177737)
DARTS = ((1597177737, 1597177739), (1597177732, 1597177735), (1597177432, 1597177435))


def launch(c):
    graph, (_, _, q), tree = pulse_gap.survey()
    for x in DE:
        for y in graph.rows[x]:
            if y > 0:
                list(graph.series((x, y), 1))
    electric = defaultdict(F)

    def add(u, v, z):
        electric[u, v] += z
        electric[v, u] -= z

    for link, z in tree.items():
        add(*link, z)
    for dart, n in zip(DARTS, (c, 2 - 2 * c, 1 + c), strict=True):
        for edge in graph.boundary[graph.face(*dart)]:
            add(*edge, n)
    return graph, q, electric, [F(0)] * len(graph.area)


def field(graph, e, b):
    for i, boundary in enumerate(graph.boundary):
        b[i] -= sum(e[edge] for edge in boundary) / 3
    for i, boundary in enumerate(graph.boundary):
        for u, v in boundary:
            delta = b[i] / (3 * graph.area[i])
            e[u, v] += delta
            e[v, u] -= delta


def release(graph, e):
    assert e[DE].denominator == 1
    detector = Sector([DE], dict(zip(DE, (5, 1), strict=True)), [int(e[DE])])
    outside = [
        sum(e[x, y] for y in graph.rows[x] if y > 0 and y not in DE)
        for x in detector.owners
    ]
    assert tuple(outside) == detector.exterior
    answer = []
    for n in (1, 2):
        v = detector.evolve(n)
        sign = np.vdot(v, v[detector.swaps[0]]).real
        answer.extend((float(abs(v[1]) ** 2), float((1 - sign) / 2)))
    return detector, answer


def ratio(rates):
    p, odd = rates[:2]
    return (0.5 - odd) / p


def predict(bc, q_initial, q_on_off):
    # No DE rates or absolute electromagnetic readings enter.
    return 8 / 3 * (ratio(bc[0]) - ratio(bc[1])) * q_initial / q_on_off


def replay(c, calibration):
    graph, q, e, b = launch(c)
    e0, q0 = e[DE], e[q]
    _, early = release(graph, e)
    field(graph, e, b)
    e1, q1 = e[DE], e[q]
    detector, late = release(graph, e)
    assert e1 == -2 and abs(late[2] - 1) < 1e-12
    # The resonant two-visit output is sharp. Resume the field from that sector.
    after = e.copy()
    after[DE] = F(detector.fluxes[1][0])
    after[DE[::-1]] = -after[DE]
    j = after[DE] - e1
    cross = sum(
        sign * b[i] / (3 * graph.area[i])
        for sign, i in ((1, graph.face(*DE)), (-1, graph.face(*DE[::-1])))
    )
    payment = pulse_gap.CHI * (after[DE] ** 2 - e1**2 - j * cross)
    field(graph, after, b.copy())
    field(graph, e, b)
    contrast = after[q] - e[q]
    forecast = predict(calibration, float(q1 - q0), float(contrast))
    return dict(
        DE=list(map(int, [e0, e1, e1 + j])),
        Q=list(map(str, [q0, q1, e[q], after[q]])),
        early=early,
        late=late,
        early_ratio=ratio(early),
        forecast=forecast,
        late_field_change=str(payment),
        late_exchange_change=RATE * (2 * late[3] - 1),
    )


def report():
    calibration = json.loads(blind_gap.OUT.read_text())["measured"][:2]
    return dict(
        DE=list(DE),
        darts=list(map(list, DARTS)),
        Q_columns=["start", "first", "second_parked", "second_released"],
        material_columns=["hop_one", "odd_one", "hop_two", "odd_two"],
        settings={str(c): replay(c, calibration) for c in [-1, 0, 1]},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
