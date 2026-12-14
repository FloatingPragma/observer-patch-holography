"""Independent v4 current, sector and charge-copy checks at the same launch."""

from itertools import product

import networkx as nx
import numpy as np
import pytest

from ...dynamics import Sector
from .tree import OPENINGS, SITES, Tree


@pytest.mark.parametrize("stock,q", ((5, -3), (4, 0), (1, 1)))
def test_native_field_and_opposite_copies(stock, q):
    assert len(OPENINGS) == 4 and all(4*abs(o.amplitude)**2 == 1 for o in OPENINGS)
    t = Tree(stock=stock)
    reference = t.survey()
    for opening in OPENINGS:
        arm = Tree(stock=stock, opening=opening)
        np.testing.assert_array_equal(arm.survey(), reference)
        assert sum(entry[2] for entry in arm.journal) == arm.flux() @ arm.flux()
    # Keep the second single outside the released sector. Rebuild every possible
    # position and field by the registered breadth-first closure of the exchanges.
    initial = {j: t.labels[j] for j in t.graph if j != t.keeper}
    edges = [e for e in t.edges if t.keeper not in e]
    v4 = Sector(edges, initial, [int(t.field.read(*e)) for e in edges])
    all_fields = {v4.owners[w.index(stock)]: f for w, f in zip(v4.words, v4.fluxes, strict=True)}
    np.testing.assert_array_equal(reference[:, [t.edges.index(e) for e in edges]],
                                  [all_fields[i] for i in t.places])
    for i, j in product(range(SITES), (0, 1)):
        stop = t.places[i+j*SITES]
        t.move(t.a, stop)
        assert t.cut(i) == -t.field.read((t.inlets[i]-1)//2, t.inlets[i]) == q
        assert t.field.enclosed([*t.inlets, *t.tips]) == q
        assert t.field.enclosed([t.a, t.b, t.keeper]) == -q
        t.move(stop, t.a)
    assert t.field.enclosed([*t.inlets, *t.tips]) == 0


def test_cross_patch_transfer_refocuses_every_cable():
    t = Tree(split=2, lead=3, spacing=4)
    loads = t.survey()
    assert nx.is_tree(t.graph) and max(dict(t.graph.degree()).values()) == 3
    previous = t.a
    for i in (*range(2*SITES), -1, -2):
        t.move(previous, t.places[i])
        np.testing.assert_array_equal(t.flux(), loads[i])
        previous = t.places[i]
    delta = (loads[:SITES]**2-loads[SITES:-2]**2).sum(axis=1)
    np.testing.assert_array_equal(delta, 18)
    for k in ("lead", "spacing", "split"):
        with pytest.raises(ValueError):
            Tree(**{k: -1})
