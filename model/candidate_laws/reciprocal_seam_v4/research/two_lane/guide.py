"""Three contacts per seat and a separate stationary store."""

from functools import lru_cache
from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...charts import booked_generators
from ...dynamics import PHASE_DENOMINATOR, RATE

LENGTH = 16
WIDTH = 4*LENGTH
SIZE = WIDTH+6
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
GAMMA = np.kron(Z, np.kron(np.eye(LENGTH), Z))
LOWER = CHARGE_THIRDS[5]


def directions():
    u = booked_generators()[:, :3, :3]
    return 2*u[:, [2, 0, 1], [1, 2, 0]].imag


def loop(path, q):
    """Multiply weak projectors in path order, retaining the electric orientation."""
    p = -booked_generators()[:, 3:, 3:]
    a = np.trace(np.linalg.multi_dot([p[i] for i in path]))
    if abs(a) < 1e-10:
        raise ValueError("Orthogonal port comparison")
    return (a/abs(a))**q


def cap(q, pole=0):
    n = directions()
    adjacent = np.flatnonzero((n @ n[pole] > 0) & (np.arange(12) != pole))
    v = n[adjacent[0]]
    angle = np.arctan2(n[adjacent] @ np.cross(n[pole], v),
                       n[adjacent] @ (v-n[pole]*(v @ n[pole])))
    return loop(adjacent[np.argsort(angle)], q)


def triangles():
    n = directions()
    return [(i, j, k) for i, j, k in combinations(range(12), 3)
            if min(n[i] @ n[j], n[j] @ n[k], n[k] @ n[i]) > 0]


def edges(q=LOWER, *, unwind=False):
    """Three matchings, each with a reciprocal phase per link."""
    phase = 1 if unwind else cap(q)**2
    if abs(abs(phase.real)-1) > 1e-12 or abs(phase.imag) > 1e-12:
        raise ValueError("Expected a real double turn")
    n = 2*LENGTH
    transverse = [(j, j+1, 1 if j < n else round(phase.real)) for j in range(0, WIDTH, 2)]
    here = [(j, j+n, -1) for j in range(n)]
    onward = [((j+2) % n, j+n, 1) for j in range(n)]
    return transverse, here, onward


def station():
    """Three disjoint settings cover every edge of one complete bipartite store."""
    return tuple([(i, 3+(i+j) % 3, 1) for i in range(3)] for j in range(3))


def odd(n, matching):
    row = np.zeros((len(matching), n))
    for k, (i, j, u) in enumerate(matching):
        row[k, i], row[k, j] = 1, -u
    return row/sqrt(2)


def links(n, matchings):
    """Apply the positive exchange price to every antisymmetric output."""
    return sum(2*RATE*v.T @ v for v in (odd(n, m) for m in matchings))


@lru_cache(maxsize=32)
def graph(q=LOWER, unwind=False, depth=0, stagger=0):
    """Depth adds a common field tail. Stagger extends only one checkerboard."""
    h = links(WIDTH, edges(q, unwind=unwind))
    extra = depth+stagger*(1+np.diag(GAMMA))/2
    h += np.diag(extra*q*q/PHASE_DENOMINATOR)
    h.setflags(write=False)
    return h


STORE = links(6, station())
DONOR = np.r_[1., -1., 0., 0., 0., 0.]/sqrt(2)


def port(bank, hand=-1):
    """Uniform over the ring, with sum or difference read across the lanes."""
    if bank not in (0, 1) or hand not in (-1, 1):
        raise ValueError("Unknown port")
    return np.kron(np.eye(2)[bank], np.tile([1., hand], LENGTH))/sqrt(2*LENGTH)


def splitter(n):
    """Butterfly layers of balanced two-output comparisons."""
    a = np.eye(1)
    while len(a) < n:
        a = np.block([[a, a], [a, -a]])/sqrt(2)
    if len(a) != n:
        raise ValueError("Need a binary tree")
    return a


def collect():
    return block_diag(splitter(2*LENGTH), splitter(2*LENGTH), splitter(2), np.eye(4))


def coupler(i, j, count):
    """Open one positive contact between collected ports. Close and undo the trees."""
    r = collect()
    u = np.eye(SIZE, dtype=complex)
    u[np.ix_([i, j], [i, j])] = expm(-1j*count*RATE*(np.eye(2)-X))
    return r.T @ u @ r


def route(bank, *, pair=False):
    """Index one of each butterfly collects the lane difference."""
    return (1, 2*LENGTH+1) if pair else (bank*2*LENGTH+1, WIDTH+1)


def mark(k):
    return np.tile(np.repeat(np.exp(2j*pi*k*np.arange(LENGTH)/LENGTH), 2), 2)


def apply(rho, op):
    return op @ rho @ op.conj().T
