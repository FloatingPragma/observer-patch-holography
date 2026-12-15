"""An A-ended and a B-ended guide exchange one lower through their shared bridge."""

from math import pi

import numpy as np

from ..open_guide import balance, wires
from .machine import Machine


class Inventory:
    contacts = 6
    added = 0
    number = 6
    blank = 3*((1 << 2)+(1 << 6)+(1 << 10))

    def __init__(self):
        self.words = np.array([w for w in range(4096) if w.bit_count() == self.number])
        self.labels = np.full(4096, -1)
        self.labels[self.words] = np.arange(len(self.words))
        self.occupied = (self.words[:, None] >> np.arange(12)) & 1
        self.left = self.occupied[:, :6].sum(axis=1)-2


class Closed(Machine):
    def __init__(self, f, other, *, graded=True, phase=1., mask=0):
        b = Inventory()
        trunk, _, loc = wires.records(b, 0, 0)
        limits = (abs(trunk).max(axis=0)//3).tolist()
        self.assemble(b, limits, f, other, None, graded, phase, held=2)
        self.cut = tuple(range(loc[2]+1, loc[3]+1))
        self.graded = graded
        self.parts = []
        h = self.generator(mask)
        for k in (0, 1, 2):
            ids = np.flatnonzero(b.left == k)
            if h[ids][:, b.left != k].nnz:
                raise ValueError("The closed middle bridge still conducts")
            e, v = np.linalg.eigh(h[ids][:, ids].toarray())
            self.parts.append((ids, e, v))

    def rotate(self, x, i, angle):
        """One adjacent signed home rotation. Work with row amplitudes."""
        a, b, sign = balance.pairs(self.book, i, i+2)
        if not self.graded:
            sign = np.ones_like(sign)
        if i == 4:
            for k in self.cut:
                self.spine[k].verify(a, b)
        c = np.cos(angle)
        s = np.sin(angle)*sign
        x[..., a], x[..., b] = c*x[..., a]-s*x[..., b], s*x[..., a]+c*x[..., b]

    def fork(self, x, hands, inverse=False, seat=0):
        """Prepare outer home combinations from the two homes at the middle cut."""
        left, right = hands
        path = ((0, pi/2), (2, -left*pi/4), (0, -pi/2),
                (8, pi/2), (6, -right*pi/4), (8, -pi/2))
        for i, t in (reversed(path) if inverse else path):
            self.rotate(x, i+seat, -t if inverse else t)

    def inputs(self, hands):
        w = self.book
        x = np.zeros(len(w.words))
        x[w.labels[w.blank]] = 1.
        y = x.copy()
        self.rotate(y, 4, -pi/2)
        self.fork(x, hands)
        self.fork(y, hands)
        return x, y

    def evolve(self, initial, k, times, shift=0.):
        ids, e, v = self.parts[k]
        if np.linalg.norm(initial[self.book.left != k]) > 1e-10:
            raise ValueError("Unexpected charge at the middle bridge")
        result = np.zeros((len(times), len(self.book.words)), complex)
        result[:, ids] = (np.exp(-1j*np.outer(times, e+k*shift))*(initial[ids] @ v)) @ v.T
        return result

    def positions(self, times, hands=(1, 1)):
        return np.stack([abs(self.evolve(x, j, times))**2 @ self.book.occupied
                         for j, x in enumerate(self.inputs(hands))])
