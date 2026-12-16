"""Five neighbouring Level 4 holders with a common static exterior."""

from functools import cache
from itertools import pairwise

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ..row_23 import pair_kick as pk

PATH = pk.PATH[:5]
EDGES = tuple(pairwise(PATH))
PARK = {1: 1, 2: 1, 3: -3}


@cache
def wiring(bias=0):
    links = pk.c.waves.wiring(False)
    assert [links[e] for e in EDGES] == [19, 23, 22, 31]
    order = tuple(sorted(EDGES, key=links.__getitem__))
    g = nx.Graph(sorted(links))
    g.remove_edges_from(EDGES)
    demand = dict.fromkeys(g, 0) | PARK | dict.fromkeys(PATH, 1)
    demand[PATH[2]] = -3
    for (a, b), v in zip(order, (bias, -bias, bias, -bias), strict=True):
        demand[a] -= v
        demand[b] += v
    ext = {}
    for a, b in reversed(list(nx.bfs_edges(g, 0, sort_neighbors=sorted))):
        if demand[b]:
            ext[b, a] = demand[b]
            demand[a] += demand[b]
    assert not demand[0]
    net = dict.fromkeys(g, 0)
    for (a, b), v in ext.items():
        assert links[a, b] == links[b, a] > 0
        net[a] += v
        net[b] -= v
    fixed = {h: net[h] for h in PATH}
    assert {h: t for h, t in net.items() if t and h not in PATH} == PARK
    return order, fixed, sorted([a, b, v] for (a, b), v in ext.items())


def location(s):
    return np.array([PATH.index(s.owners[w.index(5)]) for w in s.words])


def sector(labels, bias=0):
    """Labels follow path order. Index 2 carries the lower at release."""
    order, fixed, _ = wiring(bias)
    assert labels[2] == 5 and all(labels[i] in (1, 2, 3) for i in (0, 1, 3, 4))
    s = Sector(order, dict(zip(PATH, labels, strict=True)), [bias, -bias, bias, -bias])
    assert s.layers == ((0, 1), (2, 3))
    assert dict(zip(s.owners, s.exterior, strict=True)) == fixed
    for j, fields in zip(location(s).tolist(), s.fluxes, strict=True):
        net = fixed.copy()
        for (a, b), v in zip(order, fields, strict=True):
            net[a] += v
            net[b] -= v
        assert net == dict.fromkeys(PATH, 1) | {PATH[j]: -3}
        assert sum(fields) == 4 * (j - 2)
    return s
