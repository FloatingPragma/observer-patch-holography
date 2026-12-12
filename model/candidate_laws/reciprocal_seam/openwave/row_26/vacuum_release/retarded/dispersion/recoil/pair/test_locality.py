"""Checks on the eight-stock carrier and the two-cluster estimate."""

from collections import Counter
from fractions import Fraction as Q

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil.pair import (
    locality as a,
)


def test_trial_and_crossings():
    assert a.trial() == Q(29859, 581)
    for target in ((0, 7, -5), (1, -6, 8)):
        assert a.separated(target)["entries"] == 14560
    assert [a.contact(k) for k in (-8, 0, 8)] == [Q(46, 3), Q(-2, 3), Q(-50, 3)]


def test_explicit_colour_symmetrization():
    left = a.c.canonical(a.c.A, 1)[0]
    right = a.c.canonical((1, 8, 3), 3)[0]
    total, prediction = Counter(), Counter()
    for s in a.rgb_basis(left, right):
        total.update(a.column(s))
    for t, h in a.single_column(left).items():
        prediction.update({v: h for v in a.rgb_basis(t, right)})
    for t, h in a.single_column(right).items():
        prediction.update({v: h for v in a.rgb_basis(left, t)})
    assert total == prediction


def test_full_electric_records_and_diameter():
    c = a.c
    depths = {v: c.bfs(v, 8) for v in c.bfs(c.A, 3)}

    def diameter(state):
        stocks, field = state
        support = {x for x, _ in stocks}
        for (x, y), _ in field:
            support.update((x, y))
        return max(depths[u][v] for u in support for v in support)

    for src in a.opening(c.A):
        state = a.merge(src)
        for tgt, h in a.column(state).items():
            assert a.column(tgt)[state] == h
            assert abs(diameter(tgt) - diameter(state)) <= 1
            stocks, field = tgt
            lower = next(v for v, label in stocks if label == 5)
            assert c.gauss(((lower, *(v for v, label in stocks if label == 1)), field))


def test_recoil_and_planted_price():
    # Independent curvature from a single body's three equivalent exit directions.
    # Each canonical word contributes six exits, four with |ΔX|=1/8.
    expected = Q(4 * 34, 64 * (34**2 + 6))
    for r in (8, 17):
        item = a.release(r)
        assert Q(item["curvature"]) == expected
        assert Q(item["acceleration"]) == 0
        assert Q(item["added_price_acceleration"]) < 0
        assert abs(item["added_price_scaled"] - 1) < 0.001


def test_cut_and_weight():
    # A hop changes one diameter by at most one. Check the partition and
    # nearest-neighbour conjugation loss including both ends of the cut.
    D = np.arange(81)
    ang = np.pi * np.clip(D - 18, 0, 24) / 48
    split = np.column_stack((np.sin(ang), np.cos(ang)))
    np.testing.assert_allclose(np.sum(split**2, axis=1), 1)
    loss = 6 * (1 - np.sum(split[1:] * split[:-1], axis=1)).max()
    h = 51.481 - float(a.trial()) - 1 / 200 - loss
    assert h > 0.07
    assert h - 12 * (np.cosh(np.log(1.1)) - 1) > 0.015
    assert a.estimate(1024) < Q(4, 10**15)
    assert a.estimate(1052) == a.estimate(1024) * Q(10, 11) ** 14
