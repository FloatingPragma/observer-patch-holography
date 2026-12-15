"""Local charge and exchange rules on two odd arms, with one continuous electric cut."""

from itertools import combinations
from operator import index

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE


class Arms:
    """A fixed lower inventory with vacancies. The centre has no release hopping."""

    def __init__(self, length=5, *, fields=(-2, -1), graded=True, shared=False,
                 ends=True, gain=RATE, centre=None):
        n = index(length)
        if n < 3 or n % 2 == 0:
            raise ValueError("Both arms need odd length at least three")
        self.n = n
        self.sites = 2*n
        if len(fields) != 2:
            raise ValueError("Specify the two alternating electric backgrounds")
        self.words = np.array(list(combinations(range(2*n), n)))
        self.lookup = {tuple(w): i for i, w in enumerate(self.words)}
        self.filled = np.zeros((len(self.words), self.sites), int)
        rows = np.arange(len(self.words))
        self.filled[rows[:, None], self.words] = 1
        # Sorted representative. Which k tracks moved is coherent in channels.py.
        self.cursor = n - np.cumsum(self.filled, axis=1)[:, :-1]
        bias = np.array([index(fields[j % 2]) for j in range(2*n-1)])
        if centre is not None:
            bias[n-1] = index(centre)
        slots = np.arange(n) < self.cursor[:, :, None]
        self.links = bias[None, :, None] + 3*slots
        electric = np.sum(self.links**2, axis=(1, 2))
        if shared:
            # Pool the increments on the first slot and price the others at bias.
            electric = ((bias + 3*self.cursor)**2).sum(axis=1) + (n-1)*(bias @ bias)
        self.electric = electric / PHASE_DENOMINATOR

        self.pairs = []
        self.edges = [j for j in range(2*n-1) if j != n-1]
        self.contacts = np.zeros((len(rows), len(rows)))
        for j in range(2*n-1):
            a, b = self.filled[:, j:j+2].T
            left = rows[(a == 1) & (b == 0)]
            right = np.array([self.lookup[tuple(np.where(self.words[i] == j, j+1, self.words[i]))]
                              for i in left])
            both = rows[a*b == 1]
            self.pairs.append((left, right, both))
            if j in self.edges:
                self.contacts[left, left] += 1
                self.contacts[right, right] += 1
                self.contacts[left, right] -= 1
                self.contacts[right, left] -= 1
                if graded:
                    self.contacts[both, both] += 2
        self.end_load = self.filled[:, [0, n-1, n, 2*n-1]].sum(axis=1)
        self.gain = gain
        self.ends = ends
        self.graded = graded
        diagonal = self.electric + gain*ends*self.end_load
        self.h = gain*self.contacts + np.diag(diagonal)
        self.cost, self.modes = np.linalg.eigh(self.h)

    def launch(self):
        state = np.zeros(len(self.words), complex)
        state[self.lookup[tuple(range(1, self.sites, 2))]] = 1
        return state

    def wait(self, v, t):
        if index(t) < 0:
            raise ValueError("Wait on a nonnegative count")
        return self.modes @ (np.exp(-1j*t*self.cost)*(self.modes.T @ v))

    def adjacent(self, state, j, gate):
        """One coherent booking. The adjacent 11 phase is part of the apparatus."""
        left, right, both = self.pairs[j]
        state[left], state[right] = gate @ np.stack((state[left], state[right]))
        state[both] *= np.linalg.det(gate)

    def work(self, v):
        """Separate banks for reciprocal fields, odd signs, double loads and ends."""
        p = abs(v)**2
        prices = self.links**2 / PHASE_DENOMINATOR
        fields = np.einsum("i,ijk->j", p, prices)
        if not np.allclose(prices.sum(axis=(1, 2)), self.electric, atol=1e-12, rtol=0):
            raise ValueError("This meter requires separately priced slots")
        contacts = []
        for j in self.edges:
            left, right, both = self.pairs[j]
            odd = np.sum(abs(v[left] - v[right])**2) / 2
            contacts.append(2*self.gain*(odd + self.graded*p[both].sum()))
        end = self.gain*self.ends*(self.end_load @ p)
        return fields, np.array(contacts), end

    def prepare(self, state, unitary):
        """Compile a port rotation into adjacent bookings and phase readings."""
        u = np.array(unitary, complex)
        if u.shape != (self.sites,)*2 or not np.allclose(
                u.conj().T @ u, np.eye(self.sites), atol=1e-12, rtol=0):
            raise ValueError("Use a unitary on the enrolled ports")
        gates = []
        for col in range(self.sites):
            for j in range(self.sites-2, col-1, -1):
                a, b = u[j:j+2, col]
                if abs(b) < 1e-15:
                    continue
                gate = collapse(a, b)
                u[j:j+2] = gate @ u[j:j+2]
                gates.append((j, gate.conj().T))
        v = state * np.prod(u.diagonal()[self.words], axis=1)
        for j, gate in reversed(gates):
            self.adjacent(v, j, gate)
        return v

    def rate(self, state, port):
        """Bring the requested port to site zero. Count every output."""
        u = np.array(port, complex)
        if u.shape != (self.sites,) or abs(np.linalg.norm(u)-1) > 1e-12:
            raise ValueError("Use a normalized port")
        v = state.copy()
        for j in reversed(range(self.sites-1)):
            a, b = u[j:j+2]
            if abs(b) < 1e-15:
                continue
            gate = collapse(a, b)
            self.adjacent(v, j, gate)
            u[j:j+2] = gate @ u[j:j+2]
        return float(np.sum(abs(v[self.filled[:, 0] == 1])**2))


def collapse(a, b):
    return np.array([[a.conjugate(), b.conjugate()], [-b, a]]) / np.hypot(abs(a), abs(b))


def ports(n, line=0, arm=0):
    """The occupied majority sublattice is on the right arm at the central line."""
    if arm not in (0, 1) or not 0 <= line <= n//2 or n % 2 == 0:
        raise ValueError("Select an arm and one of its lines")
    i = np.arange(1, n+1)
    raw = np.sin(np.pi * ((n+1)//2 - line) * i / (n+1))
    u = np.zeros(2*n)
    u[n*arm:n*(arm+1)] = raw
    for parity in ((arm,) if not line else (0, 1)):
        mask = np.arange(2*n) % 2 == parity
        v = np.where(mask, u, 0)
        yield v / np.linalg.norm(v)


def central(n):
    a, = ports(n)
    b, = ports(n, arm=1)
    return a, b


def rotate(a, b, angle):
    """The angle turns b toward a."""
    return (np.eye(len(a)) + (np.cos(angle)-1)*(np.outer(a, a)+np.outer(b, b))
            + np.sin(angle)*(np.outer(a, b)-np.outer(b, a)))
