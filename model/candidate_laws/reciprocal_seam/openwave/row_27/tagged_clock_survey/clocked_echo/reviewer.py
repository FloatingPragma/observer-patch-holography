"""Recover the optical decision sets independently with the face incidence recurrence."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import asin, log, sqrt
from pathlib import Path

import sympy as sp

from ....gravity_submissions.receiver_ports import experiment as ports

HERE = Path(__file__).resolve().parent


def run():
    result = json.loads((HERE / "result.json").read_text())
    chart, nodes, chamber_edges, words, *_ = ports.original.meter.chamber(None)
    rows = json.loads((ports.HERE / "three_incident_faces.json").read_text())
    cycles, _, base = ports.bench(rows, chart)
    faces = chart["faces"] + [cycles[0]]
    edges = sorted({tuple(sorted((a, b))) for face in faces
                    for a, b in zip(face, face[1:] + face[:1])})

    def edge(a, b):
        v = sp.zeros(len(edges), 1)
        v[edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
        return v

    incidence = sp.Matrix.hstack(*(sum((edge(a, b) for a, b in zip(face, face[1:] + face[:1])),
                                          sp.zeros(len(edges), 1)) for face in faces))
    lap = incidence * incidence.T / 9
    taps = sp.Matrix.hstack(edge(251, 249), edge(254, 249), edge(42, 53)).T
    previous = sp.eye(len(edges))
    current = previous - lap
    response = [taps, taps * current]
    for _ in range(7):
        previous, current = current, 2 * current - lap * current - previous
        response.append(taps * current)

    def pulse(a, b, gain, n):
        if n <= 0:
            return sp.zeros(3, 1)
        return gain * (response[n] * edge(a, b) -
                       (response[n - 1] * edge(a, b) if n > 1 else sp.zeros(3, 1)))

    launch = [pulse(53, 42, -3, n) for n in range(9)]
    answer = [pulse(249, 202, -3, n - 4) for n in range(9)]
    kick = [4 * response[n - 3] * edge(203, 200) if n > 3 else sp.zeros(3, 1) for n in range(9)]
    assert list(launch[3])[:2] == [sp.Rational(1, 243), 0]
    assert [v[2] for v in answer[:8]] == [0] * 7 + [-sp.Rational(1, 243)]
    early = {0: set(), 1: set()}
    labels = list(product((0, 1), repeat=2))
    far = {label: set() for label in labels}
    home = {label: set() for label in labels}
    for _, values in words:
        flux = dict(base)
        for (u, v), value in zip(chamber_edges, values, strict=True):
            a, b = nodes[u], nodes[v]
            flux[min(a,b), max(a,b)] = value if a < b else -value
        initial = sp.Matrix([flux[e] for e in edges]) - edge(249, 251)
        pedestal = [m * initial for m in response]
        for tag in early:
            early[tag].add(tuple(z for n in range(4) for z in (pedestal[n] + tag*launch[n])[:2]))
        for a, b in labels:
            far[a,b].add(tuple((pedestal[4] + a*launch[4] + b*kick[4])[:2]))
            home[a,b].add(tuple((pedestal[n] + launch[n] + a*kick[n] + b*answer[n])[2] for n in (5,6,7)))
    assert len(early[0] & early[1]) == result["shared_histories_through_front"]
    for book, expected in zip((far, home), result["far_and_home_class_gaps"], strict=True):
        gap = min(max(abs(x-y) for x,y in zip(left, right, strict=True))
                  for i,j in combinations(labels, 2) for left in book[i] for right in book[j])
        assert Q(gap) == Q(expected)
    shots = result["shots_per_phase"]
    radius = sqrt(log(32/0.01)/(2*shots))
    for case in result["cases"].values():
        for changed, stored in zip(case["counts"], case["phase_intervals"], strict=True):
            lo, hi = [2*asin(sqrt(changed/shots + sign*radius)) for sign in (-1,1)]
            assert stored[0] <= lo <= hi <= stored[1]
    print("Independent incidence recurrence and sixteen clock-count enclosures verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable scientific assertions")
    run()
