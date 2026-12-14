"""Translate a charged stock among addresses by whole permutations."""

from functools import lru_cache
from math import sqrt

import numpy as np

from ... import charts
from ..charged_ring import frames

N = 120
I = np.eye(N, dtype=np.int64)
LOW, OTHER = -3*(1+sqrt(5)), 3*(sqrt(5)-1)


def key(u):
    # Use the chart matrices to identify products, never as gates on the charge.
    return tuple(np.round(u, 9).ravel())


class Words:
    def __init__(self):
        rows = list(charts.lifts())
        self.ports, self.words, self.charts = zip(*rows, strict=True)
        index = {key(v): i for i, v in enumerate(self.charts)}
        if len(index) != N:
            raise ValueError("Require both lifts of every port permutation")
        self.table = np.array([[index[key(a @ b)] for b in self.charts] for a in self.charts])
        self.unit = index[key(np.eye(5))]
        self.central = index[key(np.diag([1, 1, 1, -1, -1]))]
        self.vertices = [index[key(charts.vertex(j))] for j in range(12)]
        self.first, self.second = [self.ports.index(axis) for axis in frames.frames()[0][:2]]
        self.third = self.table[self.first, self.second]
        self.z = self.left(self.central)
        self.total = sum(self.left(j) for j in self.vertices)

    def left(self, j):
        return I[:, self.table[j]]

    def right(self, j):
        return I[:, self.table[:, j]]

    def axes(self):
        """Use the half-turn direction on odd inputs and a forward shift on even ones."""
        return np.array([.5j*(p-p.T)+(I+self.z)/2 for p in
                         (self.left(j) for j in (self.first, self.second, self.third))])

    def projector(self):
        a = self.total
        x = (a+3*I) @ (a-2*I) @ (I-self.z)
        return (a-OTHER*I) @ x/(2*(LOW-OTHER)*(LOW+3)*(LOW-2))

    def inputs(self, sign):
        """Two distinct address preparations and the same right-turn analyser."""
        if sign not in (-1, 1):
            raise ValueError("Use either sign of the right turn")
        v = self.projector()[:, [self.unit, self.second]]
        measured = (v-1j*sign*self.right(self.first) @ v)/2
        out = sqrt(60)*measured
        if np.linalg.norm(out.conj().T @ out-np.eye(2)) > 1e-12:
            raise ValueError("The two selected address modes are not orthonormal")
        return out

    def prepare(self, sign, source=None, repeats=6):
        """Uniform path choices, one refused path on the first sixteen-way flag."""
        if sign not in (-1, 1) or not isinstance(repeats, int) or repeats < 0:
            raise ValueError("Use a right sign and nonnegative repetition count")
        x = I[:, self.unit if source is None else source]
        kept = []

        def retain(v):
            kept.append(float(np.vdot(v, v).real))
            return v

        x = retain((x-self.z @ x)/2)
        x = retain((x-1j*sign*self.right(self.first) @ x)/2)
        for idle in (3, -2, *([-4]*repeats)):
            # An equal choice over twelve whole turns and four idle bookings.
            # On the second flag two unused idle paths have opposite signs.
            turned = sum(self.left(j) @ x for j in self.vertices)
            x = retain((turned+idle*x)/16)
        return x/sqrt(kept[-1]), kept

    def audit(self, sign):
        v = self.inputs(sign)

        def read(j):
            return v.conj().T @ self.left(j) @ v

        x, y = self.vertices[:2]
        spatial = frames.triad(*(frames.axis(self.charts[j][:3, :3]) for j in (x, y)))
        spin = frames.triad(*(frames.axis(frames.bloch(read(j))) for j in (x, y)))
        r = spatial @ spin.T
        errors = []
        for j, u in enumerate(self.charts):
            w = read(j)
            errors.append([np.linalg.norm(self.left(j) @ v-v @ w),
                           np.linalg.norm(r @ frames.bloch(w) @ r.T-u[:3, :3]),
                           abs(np.linalg.det(w)-1),
                           np.linalg.norm(read(self.table[self.central, j])+w)])
        return dict(sign=sign, compression=read(self.central).real.tolist(),
                    errors=np.max(errors, axis=0).tolist())


@lru_cache(maxsize=1)
def group():
    return Words()


def certificate():
    """Integer checks on the address action and signed adjacency."""
    w = group()
    t = w.table
    assert np.array_equal(t[w.unit], np.arange(N))
    assert np.array_equal(t[:, w.unit], np.arange(N))
    assert np.all(np.sort(t, axis=0) == np.arange(N)[:, None])
    assert np.all(np.sort(t, axis=1) == np.arange(N))
    for j in range(N):
        assert np.array_equal(t[t[j]], t[j, t])
    a, z = w.total, w.z
    assert np.array_equal(z, z.T) and not np.trace(z)
    assert np.all(t[w.central] == t[:, w.central])
    assert np.array_equal(a, a.T)
    for j in range(N):
        assert np.array_equal(a[t[j]][:, t[j]], a)
    x = (a+3*I) @ (a-2*I) @ (I-z)
    assert not np.any((a @ a+6*a-36*I) @ x)
    assert np.trace(x) == 720
    assert not np.any((a @ a-4*a-16*I) @ a @ (a-12*I) @ (a+3*I) @ (I+z))
    i, j, k = w.first, w.second, w.third
    assert t[i, i] == t[j, j] == t[k, k] == w.central
    assert t[i, j] == t[w.central, t[j, i]]
    return dict(words=N, trace=int(np.trace(x)), square=int(np.trace(a @ a)))
