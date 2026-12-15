"""Audit charge, history and the finite donor search independently."""

from itertools import product

import networkx as nx
import numpy as np
import pytest
import sympy as sy

from .selection import CHOICES, controller, descend, prices, selection
from .wiring import OPENINGS, PLACES, RIM, Source, cables, fields, wiring


@pytest.mark.parametrize("layout", ("paired", "opposite", "rim"))
def test_circulation_and_the_cost_of_erasing_a_path(layout):
    edges = cables(layout)
    d, p = wiring(edges)
    assert p == p.T == p*p and d*p == d
    assert p.trace() == d.rows-1
    # Compare independently with a cycle basis on the same address set.
    graph = nx.Graph(edges)
    columns = []
    for loop in nx.cycle_basis(graph):
        z = sy.zeros(len(edges), 1)
        for i, j in zip(loop, loop[1:]+loop[:1], strict=True):
            if (i, j) in edges:
                z[edges.index((i, j))] = 1
            else:
                z[edges.index((j, i))] = -1
        columns.append(z)
    c = sy.Matrix.hstack(*columns)
    assert sy.eye(len(edges))-p == c*(c.T*c).inv()*c.T
    assert p*c == sy.zeros(p.rows, c.cols)
    for i, (a, b) in enumerate(RIM):
        raw = 3*sy.eye(len(edges))[:, i]
        for parity in (0, 1):
            start, end = fields(parity, layout)[a], fields(parity, layout)[b]
            assert end == start+p*raw
            undo = (start+raw).dot(start+raw)-end.dot(end)
            assert undo == 9*(1-p[i, i]) > 0
            assert (end+c[:, 0]).dot(end+c[:, 0])-end.dot(end) == c[:, 0].dot(c[:, 0])
    if layout == "paired":
        assert (p[0, 0], p[1, 1]) == (sy.Rational(94, 135), sy.Rational(43, 54))


def test_tree_and_bare_winding_controls():
    for graph in (nx.path_graph(9), nx.balanced_tree(2, 3)):
        d, p = wiring(tuple(graph.edges))
        assert p == sy.eye(d.cols)
    for bare in (False, True):
        s = Source(bare=bare)
        s.put(0)
        before = s.field.copy()
        for edge in RIM:
            s.swap(*edge)
        assert s.stock[0] == 5 and s.d*s.field == s.charge()
        assert list(s.field-before) == [3*int(bare)]*12+[0]*(len(s.edges)-12)
        assert s.field.dot(s.field)-before.dot(before) == (108+6*sum(before[:12]))*int(bare)
        for i, j in reversed(RIM):
            s.swap(j, i)
        assert s.field == before
    # Hold the starting profile fixed and change only the twelve moves.
    initial = fields(1)[0]
    after = initial+sy.Matrix([3]*12+[0]*(len(initial)-12))
    assert after.dot(after)-initial.dot(initial) == 108


def test_strict_outcomes_and_price_replay():
    assert sum(abs(o.amplitude)**2 for o in OPENINGS) == 1
    for parity, opening in product(range(2), OPENINGS):
        s = Source(parity, opening)
        assert s.stock[18] == 5 and s.stock[21] == 4
        # Independently sum every bare comparison and project only at the end.
        current = sy.zeros(len(s.edges), 1)
        for i, j, amount, paid in s.journal:
            k, _ = s.address(i, j)
            current[k] += amount
            assert current.dot(s.project*current) == paid
        assert s.field == s.project*current
        for j in (13, 9, 3, 10, 6, 2, 0, 12):
            s.put(PLACES[j])
            assert s.d*s.field == s.charge()
            assert s.field == fields(parity)[j]


def test_common_source_and_every_strict_descent():
    scores, scale = prices("paired")
    assert scores.shape == (924, 12)
    start = Source().initial
    for j in (0, 4, 115, 460, 895, 923):
        s = Source(selected=CHOICES[j])
        assert s.initial == start
        for i in range(12):
            s.put(i)
            assert scale*s.field.dot(s.field) == scores[j, i]
    total = scores.sum(axis=1)
    ends, steps = descend(total, (1, 3))
    assert steps == 13
    assert {CHOICES[i] for i in ends} == {tuple(range(p, 12, 2)) for p in (0, 1)}
    assert sorted(ends) == np.flatnonzero(total == total.min()).tolist()
    for sizes in ((1,), (1, 2)):
        traps, _ = descend(total, sizes)
        assert len(traps) == 8
    for criterion in (scores.max(axis=1), np.ptp(scores, axis=1)):
        assert sorted(ends) == np.flatnonzero(criterion == criterion.min()).tolist()
    assert len(set(np.argmin(scores, axis=0)) - set(ends)) > 0
    assert len(selection("opposite")["minima"]) == 12
    assert selection("rim")["single_stops"] == 14
    assert Source(0, layout="rim").initial != Source(1, layout="rim").initial


def test_voltage_bound_on_all_donor_patterns():
    costs, scale = prices("paired")
    total = costs.sum(axis=1)
    twice = np.ones((len(CHOICES), 12), dtype=int)
    twice[np.arange(len(CHOICES))[:, None], np.asarray(CHOICES)] = -1
    missed = ((twice+np.roll(twice, 1, axis=1))**2).sum(axis=1)
    assert np.all(324*(total-total.min()) >= 12*scale*missed)
    np.testing.assert_array_equal(missed == 0, total == total.min())
    d, _ = wiring(cables("paired"))
    # The boundary charge of the alternating correction is supported only at the donors.
    potential = sy.zeros(d.rows, 1)
    for j in range(12):
        potential[j] = (-1)**j
        potential[27+j] = 5*(-1)**j
    assert d*d.T*potential == sy.Matrix([0]*27+[9*(-1)**j for j in range(12)])


def test_accepted_surveys_start_from_the_same_consecutive_departures():
    for o in OPENINGS:
        result = controller(o)
        assert result["parity"] == o.collar[0]
        log = result["log"]
        assert len(log) == 8 and log[0]["donors"] == tuple(range(6))
        assert log[-1]["squares"] == "2306/5"
        total = [sy.Rational(row["squares"]) for row in log]
        assert all(a > b for a, b in zip(total, total[1:]))
