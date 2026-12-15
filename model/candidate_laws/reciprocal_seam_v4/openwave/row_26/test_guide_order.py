"""Inclusive dependency intervals on one alternating guide, away from walls.

Tips share an edge or a holder, k sweeps (2k layers) apart. Contact indices
step by ±1 per layer, so at layer j the overlap has min(j,2k−j)+1 indices
of fixed parity. The total is (k+1)². For separate holder records, forward
and backward interiors have widths 2j and 2(2k−j) with centres one site
apart. The smaller interval fits inside the larger except at j=k, where
the overlap is 2k−1. Adding both tips gives 2k²+1. Neither order consults
the pulse amplitudes. This counts scheduled dependencies only, excluding
external preparation and detector operations.
"""

from collections import Counter

import networkx as nx
import pytest

from ...dynamics import _layers
from ..row_28.guide_current import geometry


@pytest.mark.parametrize(
    "k,contacts,records",
    [(1, 4, 3), (2, 9, 9), (4, 25, 33), (5, 36, 51), (8, 81, 129), (16, 289, 513)],
)
def test_inclusive_intervals(k, contacts, records):
    size, start = geometry(k + 1)
    edges = [(i, i + 1) for p in (0, 1) for i in range(p, size - 1, 2)]
    layers = _layers(edges)
    assert len(layers) == 2
    contact, record = nx.DiGraph(), nx.DiGraph()
    previous = {}
    for j in range(2 * k + 1):
        partner = list(range(size))  # Waiting holders cite only themselves.
        for slot in layers[j % 2]:
            i, h = edges[slot]
            partner[i], partner[h] = h, i
            for site in (i, h):
                if site in previous:
                    contact.add_edge(previous[site], (j, i))
                previous[site] = (j, i)
        if j:
            for i, h in enumerate(partner):
                for source in {i, h}:
                    record.add_edge((j - 1, source), (j, i))

    def widths(graph):
        first, last = (0, start), (2 * k, start)
        inside = nx.descendants(graph, first) & nx.ancestors(graph, last)
        bins = Counter(j for j, _ in inside | {first, last})
        return [bins[j] for j in range(2 * k + 1)]

    depth = [min(j, 2 * k - j) for j in range(2 * k + 1)]
    c, r = widths(contact), widths(record)
    assert c == [d + 1 for d in depth]
    assert r == [max(1, 2 * d - int(d == k)) for d in depth]
    assert sum(c) == contacts == (k + 1) ** 2
    assert sum(r) == records == 2 * k**2 + 1
