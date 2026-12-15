"""Two layers of disjoint releases. Measure propagation and the work of a promotion."""

from math import asin, cos, pi, sin, sqrt

import numpy as np

from ...dynamics import WORK_PER_PHASE
from .independent import path

PITCHES = (pi/2, 2*pi/3)


def packet(k, vector=(0, 1)):
    """Five cells at one pitch. Adjacent even and odd holders share a cell."""
    return np.kron(np.exp(1j*k*np.arange(5))/sqrt(5), vector)


def move_to_spare(k):
    """Move the probed input to holder 8, outside the four-count comparison."""
    u = packet(k)
    e = np.eye(10)[8]
    return np.eye(10) - np.outer(u-e, (u-e).conj())


def arrive(s, k):
    """Difference of mean loads at holder 4, with and without the selected input."""
    before = np.eye(10)[:, 1::2]
    after = move_to_spare(k) @ before

    def mean(cols, t):
        return sum(abs(s.evolve(t, v)[4])**2 for v in cols.T)

    return np.array([[mean(cols, t) for t in (2, 4)] for cols in (before, after)])


def rates(s, pitches=PITCHES):
    return np.array([arrive(s, k) for k in pitches])


def interval(lo, hi):
    if not 0 < lo <= hi < 1:
        raise ValueError("Unresolved on the positive half of the two-count clock")
    return lo, hi


def infer(tables, error=1e-10):
    """Invert only the two moving contrasts. Error applies per mean load."""
    tables = np.asarray(tables, float)
    if (tables.shape != (2, 2, 2) or not np.all((0 <= tables) & (tables <= 1))
            or not 0 <= error < 1):
        raise ValueError("Supply the two pairs of moving banks")
    cosines, strengths = [], []
    for full, spare in tables:
        p, q = 5*(full-spare)
        e = 10*error
        interval(p-e, p+e)
        interval(q-e, q+e)
        strengths.append((p-e, p+e))
        cosines.append(interval(sqrt((q-e)/(4*(p+e))), sqrt((q+e)/(4*(p-e)))))
    (u, v), (x, y) = cosines
    # cos(w) = 1 - 2*b^2 - a^2*(1+cos(k)). The intercept is at k = pi.
    a2 = interval(2*(x-v), 2*(y-u))
    lo, hi = interval(2*x-v, 2*y-u)
    b2 = interval((1-hi)/2, (1-lo)/2)
    c2 = interval(1-b2[1]-a2[1], 1-b2[0]-a2[0])

    def matches(sign):
        for k, (low, high) in zip(PITCHES, strengths, strict=True):
            x = [sqrt(c)*cos(k/2) + sign*sqrt(b)*sin(k/2) for c in c2 for b in b2]
            floor = 0 if min(x) <= 0 <= max(x) else min(abs(t) for t in x)
            if high < 4*a2[0]*floor**2 or low > 4*a2[1]*max(abs(t) for t in x)**2:
                return False
        return True

    signs = [j for j in (-1, 1) if matches(j)]
    if len(signs) != 1:
        raise ValueError("Moving contrasts must resolve the same orientation")
    pair = tuple(2*asin(sqrt(b)) for b in b2)
    one = (4*a2[0]*b2[0], 4*a2[1]*b2[1])
    two = (4*one[0]*lo**2, 4*one[1]*hi**2)
    return dict(pair=pair, direction=signs[0], transfer=a2, offset=b2, hold=c2, rest=(one, two))


def rest_vectors(reading):
    """Two orthogonal stationary inputs, using only the two moving contrasts."""
    a, c = [sqrt(sum(reading[key])/2) for key in ("transfer", "hold")]
    phi = np.arctan2(a, c)/2
    return (np.array([np.cos(phi), -1j*np.sin(phi)]),
            np.array([-1j*np.sin(phi), np.cos(phi)]))


def work(s, reading):
    """Keep four spectators fixed. Include the return to the first matching."""
    # Odd inputs at the four other orthogonal pitches.
    spectators = [packet(pi+2*pi*j/5) for j in range(1, 5)]
    banks = []
    for vector in rest_vectors(reading):
        inputs = [packet(pi, vector), *spectators]
        costs = []
        for t, layer in enumerate((*s.layers, s.layers[0])):
            bills = [s.work(s.evolve(t, v), layer) for v in inputs]
            costs.append([sum(b[key] for b in bills) for key in ("field", "exchange")])
        banks.append(costs)
    return np.array(banks)/WORK_PER_PHASE


def report(first):
    s = path(first)
    moving = rates(s)
    reading = infer(moving)
    rest = arrive(s, pi)
    bills = work(s, reading)
    return dict(moving=moving.tolist(), prediction=reading, stationary=rest.tolist(),
                held_out=(5*(rest[0]-rest[1])).tolist(), work=bills.tolist(),
                increment=(bills[0]-bills[1]).tolist())
