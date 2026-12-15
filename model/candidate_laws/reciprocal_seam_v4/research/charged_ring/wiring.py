"""Lift one booked current to its least-square flow without erasing any circulation."""

from functools import lru_cache
from itertools import pairwise

import networkx as nx
import sympy as sy

from ....reciprocal_seam.electric import CHARGE_THIRDS, DOUBLE, repair_terms, swap_term

OPENINGS = repair_terms(DOUBLE, 0)
RIM = tuple((j, (j+1) % 12) for j in range(12))
BRANCHES = (tuple((i, 18+i % 3) for i in range(12, 18))
            + tuple((i, i+3) for i in range(18, 24)))
PARK = (18, 24)
PLACES = (*range(12), *PARK)
SINKS = (19, 20, 22, 23, 25, 26)


def cables(layout):
    if layout == "rim":
        return RIM + tuple((i, 12+i % 6) for i in range(12)) + BRANCHES
    if layout not in ("paired", "opposite"):
        raise ValueError("Select a donor layout")
    spokes = tuple((i, 27+i) for i in range(12))
    pairs = tuple((27+i, 12+(i//2 if layout == "paired" else i % 6)) for i in range(12))
    return RIM + spokes + pairs + BRANCHES


@lru_cache(maxsize=8)
def wiring(edges):
    """Use one ground only in solving for potential differences."""
    graph = nx.Graph(edges)
    n = len(graph)
    if (not nx.is_connected(graph) or set(graph) != set(range(n))
            or len(edges) != graph.number_of_edges() or nx.number_of_selfloops(graph)
            or max(dict(graph.degree()).values()) > 3):
        raise ValueError("Use distinct cables on a connected three-gateway graph")
    d = sy.zeros(n, len(edges))
    for j, (a, b) in enumerate(edges):
        d[a, j], d[b, j] = 1, -1
    reduced = d[1:, :]
    lift = reduced.T * (reduced*reduced.T).inv()
    return sy.ImmutableMatrix(d), sy.ImmutableMatrix(lift*reduced)


class Source:
    """Sharp preparations from zero flux. Hold the six delivered colours fixed."""

    def __init__(self, parity=1, opening=OPENINGS[0], *, bare=False, layout="paired",
                 selected=None):
        if parity not in (0, 1) or opening not in OPENINGS:
            raise ValueError("Use a donor parity and a strict outcome")
        self.edges = cables(layout)
        self.graph = nx.Graph(self.edges)
        self.d, self.project = wiring(self.edges)
        self.rule = sy.eye(len(self.edges)) if bare else self.project
        self.field = sy.zeros(len(self.edges), 1)
        self.stock = [0]*len(self.graph)
        self.stock[18] = DOUBLE
        donors = tuple(range(parity, 12, 2)) if selected is None else tuple(selected)
        if len(set(donors)) != 6 or len(donors) != 6 or not set(donors) <= set(range(12)):
            raise ValueError("Select six distinct donor positions")
        offset = 0 if layout == "rim" else 27
        for j in donors if layout == "rim" else range(12):
            self.stock[offset+j] = 1
        self.initial = self.stock.copy()
        self.journal = []
        self.apply(18, 21, opening)
        if self.stock[18] != 5:
            self.swap(18, 21)
        for i, j in zip(donors, SINKS, strict=True):
            self.deliver(offset+i, j)

    def address(self, i, j):
        if (i, j) in self.edges:
            return self.edges.index((i, j)), 1
        return self.edges.index((j, i)), -1

    def apply(self, i, j, term):
        k, sign = self.address(i, j)
        if term.prior_flux != sign*self.field[k]:
            raise ValueError("Wrong incoming cable value")
        amount = sign*(term.flux-term.prior_flux)
        self.field += self.rule[:, k]*amount
        self.stock[i], self.stock[j] = term.left, term.right
        self.journal.append((i, j, amount, self.field.dot(self.field)))

    def swap(self, i, j):
        k, sign = self.address(i, j)
        self.apply(i, j, swap_term(self.stock[i], self.stock[j], sign*self.field[k]))

    def deliver(self, start, end):
        route = list(pairwise(nx.shortest_path(self.graph, start, end)))
        for i, j in route + route[-2::-1]:
            self.swap(i, j)

    def put(self, j):
        if j not in PLACES:
            raise ValueError("Use a vacant ring position or a store")
        self.deliver(self.stock.index(5), j)

    def charge(self):
        return sy.Matrix([CHARGE_THIRDS[x]-CHARGE_THIRDS[y]
                          for x, y in zip(self.stock, self.initial, strict=True)])


@lru_cache(maxsize=6)
def fields(parity, layout="paired"):
    """All active and parked positions on the same initial stock account."""
    source = Source(parity, layout=layout)
    readings = []
    for j in PLACES:
        source.put(j)
        if source.d*source.field != source.charge():
            raise ValueError("The outward readings lost charge")
        readings.append(sy.ImmutableMatrix(source.field))
    return tuple(readings)
