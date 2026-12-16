"""Charge-square ambiguity on complete references, and its limits."""

from itertools import product
from math import pi

import numpy as np

from model.candidate_laws.reciprocal_seam import electric

from ... import cell, charts
from ...research.common_source import motion
from ..row_26 import q_release, rail_work

Q = electric.CHARGE_THIRDS


def test_strict_quiet_and_exchange():
    assert Q == (0, 1, 1, 1, 0, -3, -3)
    for i, q in enumerate(Q):
        assert q * q == 4 * (i in (1, 2, 3)) - 3 * q
    for a, b in product(range(7), repeat=2):
        terms = electric.repair_terms(a, b, 2)
        if {a, b} == {0, 6}:
            assert {(t.left, t.right) for t in terms} == {(4, 5), (5, 4)}
        for t in (*terms, electric.swap_term(a, b, 2)):
            x, y = Q[t.left], Q[t.right]
            assert x - Q[a] == t.flux - 2 == Q[b] - y
            assert x * x + y * y == Q[a] ** 2 + Q[b] ** 2


def test_ports_and_complete_cell_reference():
    # A weak pulse can change the bare charge, but not the colour count.
    turns = np.array([charts.pulse(p, pi / 6) for p in range(12)])
    assert np.max(abs(turns[:, :3, 3:])) < 1e-13
    assert np.max(abs(turns[:, 3:, :3])) < 1e-13
    assert np.max(abs(turns[:, 3, 4])) > 0.1
    for i in cell.LABELS:
        tail, held = cell.reference(i)
        for x in (0, -Q[i]):  # A to B, before and after transport
            div = (held[0] + x, -x, *np.diff((*held, 0)))
            assert tuple(div[2:]) == tuple(Q[k] for k in tail)
            assert sum(div) == 0 and sum(v * v for v in div) == 12


def test_every_tree_placement_and_unbalanced_control():
    faces, data = rail_work.survey()
    path, _, _ = rail_work.launch(faces, data)
    incidence = np.zeros((10, 11), dtype=int)
    for k, (a, b, *_) in enumerate(data["edges"]):
        incidence[k, a], incidence[k, b] = 1, -1
    q = rail_work.charges()
    flux = q @ path
    assert np.array_equal(flux @ incidence, q)
    assert len(q) == 1320 and np.all((q**2).sum(axis=1) == 12)
    for k, (a, b, *_) in enumerate(data["edges"]):
        move = (q[:, b] - q[:, a])[:, None] * incidence[k]
        for defect in (0, 1):
            div = flux @ incidence + defect * incidence[k]
            delta = ((div + move) ** 2 - div**2).sum(axis=1)
            assert np.array_equal(delta, 4 * defect * (q[:, b] - q[:, a]))
            if defect:
                assert 12 in delta


def test_mobile_and_parked():
    (words, _, _, cuts), _, _ = motion.sector(10)
    q = np.diff(cuts, prepend=0, axis=1)
    assert len(q) == 1260 and np.array_equal(q, np.asarray(Q)[words])
    assert np.all((q**2).sum(axis=1) == 24)
    for parked, mobile in ((4, 24), (5, 15)):
        rows = q[words[:, -1] == parked, :-1]
        assert len(rows) == 252 and np.all((rows**2).sum(axis=1) == mobile)


def test_different_closures_are_not_price_differences():
    _, homes, panel, indices = q_release.apparatus()
    divs = []
    for i in indices:
        e = q_release.sharp(homes, panel, i, False)
        div = [sum(v for (a, _), v in e.items() if a == h) for h in homes.values()]
        assert sum(div) == 0 and sum(x * x for x in div) == 24
        divs.append(div)
    # Closure order AD, AC, BD, BC. Common exterior cancels.
    assert q_release.NAMES == ("AD", "AC", "BD", "BC")
    q = np.asarray(divs, dtype=int)
    squares = ((q[:, None] - q[None, :]) ** 2).sum(axis=2)
    assert squares.tolist() == [
        [0, 32, 32, 64],
        [32, 0, 64, 32],
        [32, 64, 0, 32],
        [64, 32, 32, 0],
    ]
    assert np.array_equal(q[0] + q[3], q[1] + q[2])
