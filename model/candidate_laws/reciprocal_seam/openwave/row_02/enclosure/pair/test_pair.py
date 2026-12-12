"""Separate graph solve, all low-energy placements and integer phase space."""

from itertools import combinations
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.pair import (
    measure as m,
)

R = json.loads(m.OUT.read_text())
Q = sp.Rational


def test_replay():
    assert R == m.run()


def test_independent_solve():
    # Omit a different owner and impose zero circulation directly.
    lift = m.D[1:, :].col_join(m.C.T).inv()
    for row in R["records"]:
        sharp = sp.Matrix(list(map(Q, row["links"])))
        gradient = lift * sp.Matrix([m.native.Q[t] for t in row["stocks"][1:]] + [0])
        assert m.price(gradient) == Q(row["stationary"])
        assert not any(m.D * (sharp - gradient))
        assert m.price(sharp - gradient) == Q(row["circulation"])
    for n, summary in enumerate(R["census"], 1):
        minima = []
        for centres in combinations(range(10), n):
            peers = [
                a if b in centres else b
                for a, b in m.EDGES
                if (a in centres) != (b in centres)
            ]
            if len(set(peers)) == 3 * n:
                minima.append([m.SITES[i] for i in centres])
        assert minima == summary["centres"]


def test_near_and_separated():
    start, near, _, _, far = R["records"]
    e = sp.Matrix(list(map(Q, near["links"])))
    a = -(m.D[0, :] + m.D[2, :]).T
    mismatch = m.D * (e - a)
    assert list(mismatch) == [0, -1, 0, 0, 1, 0, 0, 0, 0, 0]
    assert m.price(e - a) == Q(1, 24) and not a.dot(e - a)
    h = sp.Matrix(list(map(Q, far["links"])))
    final = -(m.D[0, :] + m.D[3, :]).T
    assert h - final == m.C / 2
    assert all(
        Q(b) - Q(x) in sp.ZZ for b, x in zip(start["links"], far["links"], strict=True)
    )
    assert all(Q(z) % 1 == Q(1, 2) for z in start["links"][:6])
    assert near["stored"] == far["stored"] and near["B"] == "0" and far["B"] == "-1"
    assert m.price(final) == 2 * m.price(m.D[0, :]) == Q(1, 6)
