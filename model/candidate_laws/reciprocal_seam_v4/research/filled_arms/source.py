"""Book currents from zero on a path with passive colour donors at each root."""

from itertools import pairwise, product
from operator import index

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import (
    DOUBLE, ElectricField, repair_terms, swap_term,
)

OPENINGS = repair_terms(DOUBLE, 0)


def charges(bias):
    """Electric squares at every stop of one lower. Parked side terms cancel."""
    b = np.asarray(bias)
    positions = np.arange(len(b)+1)[:, None]
    fields = b + 3*(np.arange(len(b)) < positions)
    return (fields**2).sum(axis=1)


def spread(bias):
    return int(np.ptp(charges(bias)))


def choose(sites, first):
    """Minimize the variation of the electric bill on overlapping two-link probes."""
    if sites < 3 or first not in (0, 1):
        raise ValueError("Supply a path and one shared tie bit")
    options = (0, -1, -2)
    least = min(spread([x]) for x in options)
    chosen = [[x for x in options if spread([x]) == least][first]]
    while len(chosen) < sites-1:
        chosen.append(min(options, key=lambda x: spread([chosen[-1], x])))
    return tuple(chosen)


class Source:
    """A tree with at most three incident links. All stored readings are changes."""

    def __init__(self, sites, opening):
        if sites < 3 or opening not in OPENINGS:
            raise ValueError("Use one of the recorded strict outcomes")
        self.roots = range(sites)
        self.sides = [(sites+2*i, sites+2*i+1) for i in self.roots]
        self.custody = 3*sites
        self.graph = nx.path_graph(sites)
        for root, (near, far) in enumerate(self.sides):
            nx.add_path(self.graph, (root, near, far))
        self.graph.add_edge(self.sides[0][1], self.custody)
        self.links = ElectricField(self.graph.edges)
        self.labels = dict.fromkeys(self.graph, 0)
        self.labels[0] = DOUBLE
        for near, _ in self.sides[:-1]:
            self.labels[near] = 1
        self.labels[self.sides[0][1]] = 2
        self.initial = self.labels.copy()
        self.journal = []
        self.apply(0, 1, opening)
        if self.labels[0] != 5:
            self.move(0, 1)
        self.deliver(1, self.custody)

    def apply(self, i, j, term):
        self.links.apply_term(i, j, term)
        self.labels[i], self.labels[j] = term.left, term.right
        self.journal.append((i, j, term))

    def move(self, i, j):
        self.apply(i, j, swap_term(self.labels[i], self.labels[j], self.links.read(i, j)))

    def deliver(self, start, stop):
        route = list(pairwise(nx.shortest_path(self.graph, start, stop)))
        for i, j in route + route[-2::-1]:
            self.move(i, j)

    def settle(self, first):
        self.deliveries(choose(len(self.roots), first))

    def deliveries(self, target):
        """One through delivery followed by local transfers, including the controls."""
        if any(self.fields()):
            raise ValueError("Settle the path from zero")
        if len(target) != len(self.roots)-1 or not set(target) <= {-1, -2}:
            raise ValueError("Each link accepts one or two colour transfers")
        self.deliver(self.sides[0][1], self.sides[-1][1])
        for j, value in enumerate(target):
            if value == -2:
                destination = self.sides[j+1][int(j+2 < len(self.roots))]
                self.deliver(self.sides[j][0], destination)
        if self.fields() != tuple(target):
            raise ValueError("Booked current disagrees with the local choice")

    def fields(self):
        return tuple(self.links.read(i, j) for i, j in pairwise(self.roots))

    def position(self, position):
        if not 0 <= index(position) < len(self.roots):
            raise ValueError("Destination outside the guide")
        source, = [j for j in self.roots if self.labels[j] == 5]
        self.deliver(source, position)

    def cost(self):
        return sum(self.links.read(i, j)**2 for i, j in self.graph.edges)


def source_receipt(sites, first):
    """Track-by-track costs including the strict records and the donor operations."""
    outcomes = []
    for opening in OPENINGS:
        arm = Source(sites, opening)
        arm.settle(first)
        parked = arm.cost() - sum(f*f for f in arm.fields())
        prices = []
        value = 0
        for _, _, term in arm.journal:
            value += term.flux**2 - term.prior_flux**2
            prices.append(value)
        if prices[-1] != arm.cost():
            raise ValueError("Unbalanced electric increments")
        outcomes.append(dict(probability=float(abs(opening.amplitude)**2),
                             swaps=len(prices)-1, peak=max(prices), final=value, side=parked))
    return outcomes


def competition():
    """Compare electric bills at all ten stops, including the parked branches."""
    for bias in product((-1, -2), repeat=9):
        source = Source(10, OPENINGS[0])
        source.deliveries(bias)
        path = charges(bias)
        total = path + source.cost() - path[0]
        yield bias, dict(spread=int(np.ptp(total)), peak=int(total.max()),
                         total=int(total.sum()), path_peak=int(path.max()))
