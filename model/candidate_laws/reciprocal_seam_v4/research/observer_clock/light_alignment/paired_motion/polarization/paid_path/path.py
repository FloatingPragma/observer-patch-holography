"""One local work reserve per cut. No orientation labels on occupied charges."""

from itertools import combinations
from operator import index

import numpy as np
from scipy.linalg import expm

from ......work import rule


def cuts(size, number):
    """The cut after i sites sees between lo and hi lowers on its right."""
    if not 0 <= number <= size:
        raise ValueError("Check path inventory")
    for i in range(size+1):
        lo, hi = max(0, number-i), min(number, size-i)
        origin = 3*(lo+hi)//2
        yield origin, (3*hi-origin)**2


def record(size, seats):
    if tuple(sorted(set(seats))) != seats or any(i < 0 or i >= size for i in seats):
        raise ValueError("Expected distinct seats in path order")
    profile = list(cuts(size, len(seats)))
    remaining = len(seats)
    fields = []
    reserves = []
    for i in range(size-1):
        remaining -= i in seats
        origin, total = profile[i+1]
        flux = 3*remaining-origin
        fields.append(flux)
        reserves.append(total-flux*flux)
    return tuple(fields), tuple(reserves)


class Line:
    """Full occupation sector for a small registered path with optional reserve limits."""

    def __init__(self, size, number, limits=None):
        if size < 2:
            raise ValueError("A path needs at least one contact")
        self.size = size
        self.number = number
        self.profile = list(cuts(size, number))
        self.total = (tuple(x[1] for x in self.profile[1:-1]) if limits is None
                      else tuple(map(index, limits)))
        if len(self.total) != size-1 or min(self.total) < 0:
            raise ValueError("One nonnegative capacity per link")
        self.records = {}
        for seats in combinations(range(size), number):
            f, _ = record(size, seats)
            levels = tuple(t-x*x for t, x in zip(self.total, f))
            if min(levels) >= 0:
                self.records[seats] = f, levels
        if not self.records:
            raise ValueError("The chosen bank cannot fund any preparation")
        self.words = tuple(self.records)
        self.index = {w: i for i, w in enumerate(self.words)}
        self.flags = np.array([[j in w for j in range(size)] for w in self.words], int)
        self.perm = [self.exchange(i) for i in range(size-1)]

    def exchange(self, edge):
        order = []
        for seats, (fields, levels) in self.records.items():
            i, j = edge, edge+1
            out = rule.exchange(5*int(i in seats), 5*int(j in seats), fields[i], levels[i])
            dest = set(seats)-{i, j}
            if out.term.left:
                dest.add(i)
            if out.term.right:
                dest.add(j)
            word = tuple(sorted(dest))
            f, b = list(fields), list(levels)
            f[edge], b[edge] = out.term.flux, out.reserve
            if (tuple(f), tuple(b)) != self.records[word]:
                raise ValueError("A field or store history distinguishes the destinations")
            order.append(self.index[word])
        p = np.eye(len(order))[:, order]
        if not np.array_equal(p, p.T):
            raise ValueError("Check the reverse payment")
        return p

    def phase(self, angles):
        return np.diag(np.exp(1j*(self.flags @ angles)))

    def visit(self, edge, paid=True):
        """Remove only the common bank phase. The unpaid branch retains every field."""
        s = self.perm[edge]
        h = rule.RATE*(np.eye(len(s))-s)
        if not paid:
            h += np.diag([sum(x*x for x in f)/rule.PHASE_DENOMINATOR
                          for f, _ in self.records.values()])
        return expm(-1j*h)

    def rotate(self, edge, angle, *, longer=False, paid=True):
        """A fixed contact schedule and scalar voltages. All inputs see the same command."""
        u = self.visit(edge, paid)
        left = self.flags[:, edge]
        right = self.flags[:, edge+1]
        theta = angle-np.pi/2 if longer else angle
        voltage = np.diag(np.exp(1j*theta*(right-left)))
        start = np.diag(np.exp(1j*np.pi*right)) if longer else np.eye(len(u))
        return u @ voltage @ np.linalg.matrix_power(u, 5 if longer else 3) @ start
