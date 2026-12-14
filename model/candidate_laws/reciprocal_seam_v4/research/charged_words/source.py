"""One strictly opened lower, its upper, and two equal-depth trees of addresses."""

from itertools import pairwise
from operator import index

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import DOUBLE, ElectricField, swap_term
from ..internal_charge.tree import OPENINGS
from .words import N


class Source:
    def __init__(self, opening=OPENINGS[0], *, lead=0, paired=False):
        if opening not in OPENINGS or index(lead) < 0:
            raise ValueError("Choose one opening and nonnegative extra lead")
        self.a, self.b = 0, 1
        self.graph = nx.path_graph(3)
        self.neutral = (1, 2)
        self.fans = []
        self.seats = []
        for _ in range(2):
            start = max(self.graph)+1
            # Retain exactly the paths ending in the 120 booked words.
            for leaf in range(127, 127+N):
                child = leaf
                while child:
                    parent = (child-1)//2
                    self.graph.add_edge(start+parent, start+child)
                    child = parent
            new = max(self.graph)+1
            path = (self.a, *range(new, new+lead), start)
            nx.add_path(self.graph, path)
            self.fans.append((path[1], self.a))
            near = tuple(range(start+127, start+127+N))
            far = tuple(range(new+lead, new+lead+N))
            self.graph.add_edges_from(zip(near, far, strict=True))
            self.seats.append((far, near))
        self.edges = tuple(self.graph.edges)
        if not nx.is_tree(self.graph) or max(dict(self.graph.degree()).values()) > 3:
            raise ValueError("Address paths must use the enrolled tree")
        self.field = ElectricField(self.edges)
        self.labels = dict.fromkeys(self.graph, 0)
        self.labels[self.a] = DOUBLE
        if paired:
            self.labels[2] = DOUBLE
        self.bill = 0
        self.apply(self.a, self.b, opening)
        if self.labels[self.a] != 5:
            self.move(self.a, self.b)
        if self.labels[self.a] != 5 or self.labels[self.b] != 4 or self.bill:
            raise ValueError("The opening did not close the initial field")

    def populate(self, left, right, opening=OPENINGS[0]):
        """A second strict opening for the two-charge comparison."""
        if self.labels[2] != DOUBLE or opening not in OPENINGS:
            raise ValueError("Require a second unopened double")
        self.move(self.a, self.seats[0][1][left])
        self.move(self.b, self.a)
        self.apply(2, self.b, opening)
        if self.labels[2] == 5:
            self.move(2, self.b)
        self.move(self.b, self.seats[1][1][right])

    def exchange(self):
        for lhs, rhs in zip(*self.seats, strict=True):
            for i, j in zip(lhs, rhs, strict=True):
                self.move(i, j)

    def apply(self, i, j, term):
        self.field.apply_term(i, j, term)
        self.labels[i], self.labels[j] = term.left, term.right
        self.bill += int(term.flux**2-term.prior_flux**2)

    def move(self, i, j):
        """Exchange just the ends and reverse every intermediate displacement."""
        path = list(pairwise(nx.shortest_path(self.graph, i, j)))
        for x, y in (*path, *reversed(path[:-1])):
            self.apply(x, y, swap_term(self.labels[x], self.labels[y], self.field.read(x, y)))

    def read(self, side, e, k):
        far, near = self.seats[side]
        i, j = far[k], near[k]
        x, y = self.fans[side]
        if self.labels[(i, j)[e]] != 5:
            raise ValueError("The lower did not reach the addressed seat")
        return (self.field.read(x, y), self.field.read(y, x), self.field.read(i, j),
                self.field.read(j, i), self.bill)

    def survey(self):
        rows = []
        for side, seats in enumerate(self.seats):
            for e, ports in enumerate(seats):
                for k, stop in enumerate(ports):
                    self.move(self.a, stop)
                    rows.append(self.read(side, e, k))
                    self.move(stop, self.a)
        if self.bill:
            raise ValueError("Unreturned field")
        return np.array(rows, dtype=int).reshape(2, 2, N, 5)

    def translation(self, permutation, side=0):
        """Book a permutation as transpositions on each rail, including inactive inputs."""
        if sorted(permutation) != list(range(N)):
            raise ValueError("Need one image per address")
        seen = set()
        for start in range(N):
            if start in seen:
                continue
            j = start
            seen.add(j)
            while permutation[j] != start:
                j = permutation[j]
                seen.add(j)
                for seats in self.seats[side]:
                    self.move(seats[start], seats[j])
