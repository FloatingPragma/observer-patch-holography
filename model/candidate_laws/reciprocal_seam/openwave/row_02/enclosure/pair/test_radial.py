"""Check the distance bound by a direct projection and two alternative ledgers."""

from itertools import combinations
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.pair import (
    radial as r,
)

R = json.loads(r.OUT.read_text())
Q = sp.Rational


def test_projection_and_fourth_count():
    assert r.run() == R
    raw = [sp.Matrix(list(map(Q, t["waits"][0]))) for t in R["records"]]
    h = [r.p.G * r.p.D * z for z in raw]
    assert [r.p.price(z) for z in h] == list(map(Q, R["prices"]))
    assert [r.p.price(x - y) for x, y in combinations(h, 2)] == list(
        map(Q, R["distance_squares"])
    )
    centre = -r.p.D[0, :].T
    assert sum(h, sp.zeros(10, 1)) / 4 == centre
    assert r.p.price(sum(raw, sp.zeros(10, 1)) / 4) == Q(1, 8)
    residual = sp.Matrix.hstack(*[z - centre for z in h])
    assert residual.nullspace() == [sp.ones(4, 1)]
    assert r.p.price(centre) == Q(R["radial"]) == Q(1, 12)


def test_material_control():
    # Same ten singles with zero total electric charge, positive alternative prices.
    for rate in [Q(1, 36), -Q(1, 12)]:

        def bill(q):
            return Q(1, 12) + rate * q

        assert min(bill(q) for q in (-3, 0, 1)) >= 0
        for trial in R["records"]:
            e = sp.Matrix(list(map(Q, trial["waits"][0])))
            assert sum(bill(q) for q in r.p.D * e) == Q(5, 6)
        assert Q(1, 12) + bill(-3) in (Q(1, 12), Q(5, 12))
