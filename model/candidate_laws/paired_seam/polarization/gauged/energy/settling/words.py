"""Mean of the normal ordered rule on a measured, locally half-filled word."""

from dataclasses import dataclass

import numpy as np

from ......reciprocal_seam_v6.geometry import load_sphere
from ....law import Law, hopping
from ...law import prices
from ..law import Repair


# One occupied X orbital per component and spin. A plus bit denotes negative X.
STRENGTH = tuple(g for g, count in Law().blocks().values() for _ in range(2*count))
SQUARE = sum(g*g for g in STRENGTH)
FULL = sum(STRENGTH)
MAX_WORD = 2**len(STRENGTH)-1
BALANCED = sum(1 << k for k in range(0, len(STRENGTH), 2))
BIT = 2*((np.arange(MAX_WORD+1)[:, None] >> np.arange(len(STRENGTH))) & 1)-1
HAND = BIT @ STRENGTH
BOND = Law().contact*(1+1/49)


@dataclass(frozen=True)
class Carrier:
    level: int
    neighbours: np.ndarray
    weight: np.ndarray
    on_site: np.ndarray
    loops: tuple
    ballot: np.ndarray


def carrier(level):
    g = load_sphere(level)
    nb = g["nb"]
    t = hopping(g)
    w = np.empty((*nb.shape, 2, 2))
    for a in range(2):
        for b in range(2):
            rows = np.repeat(2*np.arange(len(nb))+a, 3)
            z = t[rows, 2*nb.ravel()+b]
            w[:, :, a, b] = abs(np.asarray(z).reshape(nb.shape))**2
    diagonal = abs(t.diagonal().reshape(-1, 2))**2
    v = w.sum(axis=(1, 3))+diagonal
    if (v.max() >= 28 or not np.allclose(v[:, 0], v[:, 1])
            or not np.allclose(w, w[:, :, ::-1, ::-1])):
        raise ValueError("Outside the checked spin and energy bounds")
    return Carrier(level, nb, w, diagonal,
                   tuple(tuple(map(int, row)) for row in g["corner_loops"]), g["ballot"])


def fields(net, loop=None):
    """Either zero electric word or a unit of circulation on a single simple face."""
    e = np.zeros(len(net.neighbours))
    if loop is not None:
        if loop not in net.loops or len(set(loop)) != len(loop):
            raise ValueError("Need one oriented face")
        for a, b in zip(loop, loop[1:]+loop[:1], strict=True):
            if b not in net.neighbours[a]:
                raise ValueError("Missing edge")
            e[a] += prices()[1]/2
            e[b] += prices()[-1]/2
    return e


def exchange_cost(left, right, weight):
    """Squared projected hop on a link, summed over components and spins."""
    a = BIT[left].reshape(*np.shape(left), 5, 2, 1)
    b = BIT[right].reshape(*np.shape(right), 5, 1, 2)
    return ((a != b).sum(axis=-3)*weight).sum(axis=(-2, -1))


def energy(net, counters, words, repair=Repair(), loop=None):
    """Expectation in a counter, X and electric word, counted once per link."""
    q, w = np.asarray(counters), np.asarray(words)
    nb = net.neighbours
    if (q.shape != (len(nb),) or w.shape != q.shape
            or not np.isin(q, np.arange(-3, 4)).all()
            or w.dtype.kind not in "iu" or np.any((w < 0) | (w > MAX_WORD))):
        raise ValueError("Incomplete home word")
    q = q.astype(float)
    e = fields(net, loop)
    k = -q*HAND[w]
    hops = exchange_cost(w[:, None], w[nb], net.weight)
    bare = (Law().cost*q**2+k+e+BOND/2*((q[:, None]-q[nb])**2).sum(axis=1))
    normal = k*(k+k[nb].mean(axis=1))-SQUARE*q**2-2*hops.sum(axis=1)/3
    field = k*(e+e[nb].mean(axis=1))
    return float((bare-repair.coupling*(normal/2+field)).sum()+len(net.loops))
