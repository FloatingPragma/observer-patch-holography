"""Check the electric ledger independently at each booking and each held stop."""

from fractions import Fraction
from itertools import product

import networkx as nx
import numpy as np
import pytest

from ....reciprocal_seam.electric import CHARGE_THIRDS
from .independent import path
from .source import OPENINGS, Source, charges, choose, competition, source_receipt, spread


def replay(source):
    q = CHARGE_THIRDS
    labels = source.initial.copy()
    field = dict.fromkeys(source.graph.edges, 0)
    for k, (i, j, term) in enumerate(source.journal):
        key = (i, j) if (i, j) in field else (j, i)
        sign = 1 if key == (i, j) else -1
        assert field[key] == sign*term.prior_flux
        if k:
            assert (term.left, term.right) == (labels[j], labels[i])
        change = q[term.left]-q[labels[i]]
        assert change == q[labels[j]]-q[term.right]
        field[key] += sign*change
        assert field[key] == sign*term.flux
        labels[i], labels[j] = term.left, term.right
    assert source.labels == labels
    for (i, j), value in field.items():
        assert value == source.links.read(i, j) == -source.links.read(j, i)
    for i, label in labels.items():
        outward = sum(source.links.read(i, j) for j in source.graph[i])
        assert q[label] - outward == q[source.initial[i]]


@pytest.mark.parametrize("first", (0, 1))
def test_every_opening_and_return(first):
    assert len(OPENINGS) == 4
    for coin in (0, 1):
        assert sum(abs(o.amplitude)**2 for o in OPENINGS if o.collar[0] == coin) == Fraction(1, 2)
    for opening, bill in zip(OPENINGS, source_receipt(10, first), strict=True):
        arm = Source(10, opening)
        assert nx.is_tree(arm.graph) and max(dict(arm.graph.degree()).values()) == 3
        assert arm.fields() == (0,)*9
        arm.settle(first)
        initial = arm.labels.copy()
        path_cost = charges(arm.fields())
        assert arm.labels[arm.custody] == 4 and arm.labels[0] == 5
        assert bill["probability"] == .25 and bill["final"] == bill["peak"] == (37, 46)[first]
        assert bill["side"] == (16, 22)[first] and bill["swaps"] in ((60, 61), (65, 66))[first]
        s = path(first, opening)
        for i in [*range(10), 3, 5, 0]:
            arm.position(i)
            replay(arm)
            assert arm.cost() == bill["side"] + path_cost[i]
            assert tuple(arm.links.read(*e) for e in s.edges) == s.fluxes[i]
            assert tuple(arm.labels[j] for j in arm.roots) == s.words[i]
        assert arm.labels == initial
        with pytest.raises(ValueError):
            arm.settle(0)


def test_selection_and_competing_prices():
    rows = dict(competition())
    assert len(rows) == 512
    assert {b for b, r in rows.items() if r["spread"] <= 3} == {choose(10, j) for j in (0, 1)}
    assert rows[(-1,)*9]["total"] == min(r["total"] for r in rows.values()) == 265
    assert min(r["peak"] for r in rows.values()) == 34
    assert sum(r["path_peak"] == 24 for r in rows.values()) == 84
    for bias, row in rows.items():
        if row["spread"] == 3:
            assert row["peak"] > 34 and row["total"] > 265
        assert (row["spread"] % 3) == 0
    # Wider class on the local comparison, including the zero-transfer choice.
    assert {b for b in product(range(-6, 6), repeat=2) if spread(b) <= 3} == {
        (-1, -2), (-2, -1)}
    for first in (0, 1):
        assert np.ptp(charges(choose(202, first))) == 3
    with pytest.raises(ValueError):
        choose(10, 2)
