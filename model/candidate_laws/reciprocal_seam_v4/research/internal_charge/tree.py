"""Measure each charge placement by native integer moves from one opening."""

from itertools import pairwise
from operator import index

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import DOUBLE, ElectricField, repair_terms, swap_term
from ...dynamics import PHASE_DENOMINATOR

OPENINGS = repair_terms(DOUBLE, 0)
SIDE = 4
SITES = SIDE**3


class Tree:
    """A balanced fan with one internal cable at each of its 64 inlet holders."""

    def __init__(self, *, lead=0, spacing=1, stock=5, opening=OPENINGS[0], split=1, bias=0):
        if index(lead) < 0 or index(spacing) < 1 or index(split) < 1:
            raise ValueError("Invalid cable counts")
        if stock not in (1, 4, 5) or opening not in OPENINGS:
            raise ValueError("Use a colour or one of the two singles after a strict opening")
        self.stock = stock
        self.graph = nx.balanced_tree(2, 6)
        self.inlets = tuple(range(SITES-1, 2*SITES-1))

        def extend(root, n):
            new = range(len(self.graph), len(self.graph)+n)
            nx.add_path(self.graph, (root, *new))
            return new[-1]

        self.tips = tuple(extend(x, split) for x in self.inlets)
        self.a = extend(0, 1+lead)
        self.b = extend(self.a, spacing)
        self.keeper = extend(self.b, 1)
        self.places = (*self.tips, *self.inlets, self.a, self.b)
        self.edges = tuple(self.graph.edges)
        # A supplied background on each final edge. Both endpoints are inside the cut.
        background = {(j, next(iter(self.graph[j]))): index(bias) for j in self.tips}
        self.field = ElectricField(self.edges, initial=background if bias else None)
        self.labels = dict.fromkeys(self.graph, 0)
        self.journal = []
        self.labels[self.a] = stock
        if stock != 1:
            self.labels[self.a] = DOUBLE
            neighbour = nx.shortest_path(self.graph, self.a, self.b)[1]
            self.apply(self.a, neighbour, opening)
            if self.labels[self.a] != stock:
                self.swap(self.a, neighbour)
            self.move(neighbour, self.keeper)

    def apply(self, i, j, term):
        self.field.apply_term(i, j, term)
        self.labels[i], self.labels[j] = term.left, term.right
        self.journal.append((i, j, term.flux**2-term.prior_flux**2))

    def swap(self, i, j):
        self.apply(i, j, swap_term(self.labels[i], self.labels[j], self.field.read(i, j)))

    def move(self, i, j):
        edges = list(pairwise(nx.shortest_path(self.graph, i, j)))
        for x, y in edges:
            self.swap(x, y)

    def flux(self):
        values = [self.field.read(i, j) for i, j in self.edges]
        if any(f.denominator != 1 for f in values):
            raise ValueError("This reader requires integer currents")
        return np.array(values, dtype=int)

    def survey(self):
        """Close the path after every booking. The other single stays at the keeper."""
        if self.labels[self.a] != self.stock:
            raise ValueError("Prepare at the first store")
        start = self.flux()
        readings = []
        for j in self.places:
            self.move(self.a, j)
            readings.append(self.flux())
            self.move(j, self.a)
        if not np.array_equal(start, self.flux()):
            raise ValueError("Unreturned current")
        return np.array(readings)

    def bills(self):
        return (self.survey()**2).sum(axis=1)/PHASE_DENOMINATOR

    def cut(self, j):
        """The one outward reading toward the root, in thirds of a charge."""
        inlet = self.inlets[j]
        return self.field.read(inlet, (inlet-1)//2)
