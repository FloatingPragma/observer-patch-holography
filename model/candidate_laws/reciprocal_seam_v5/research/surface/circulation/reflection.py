"""Reversible counter and canonical electric path, including every port exchange."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from . import axes, boundary, motion, window
from ..dipole.return_path import LENGTH


def conjugate(key):
    r, s = key[:3], key[3:]
    return boundary.add(r, s)+tuple(-i for i in s)


def turn(site, port, delta, accepts):
    _, key, sign = site
    trial = boundary.add(key, delta if sign == 1 else tuple(-i for i in delta))
    if accepts(trial):
        return port, trial, sign
    return port, key, -sign


@dataclass
class Bank:
    root: int
    charge: bool
    port: np.ndarray
    key: np.ndarray
    sign: np.ndarray
    left: np.ndarray
    right: np.ndarray
    h: sparse.csr_matrix
    size: int

    def lift(self, v):
        return v[self.port]/np.sqrt(self.size)

    def coordinates(self):
        return (self.key[:, :3]+axes.PHI*self.key[:, 3:])/2


def build(limit, width=6.5, root=3, charge=True):
    """Enumerate the complete connected component by following all five swaps."""
    @lru_cache(maxsize=None)
    def accepts(key):
        return window.inside(key, width) and window.inside(conjugate(key), limit)

    if limit is None or width is None:
        raise ValueError("Both cuts are needed for finite enumeration")
    start = root, boundary.ZERO, 1
    if not accepts(boundary.ZERO):
        raise ValueError("Origin missing")
    states = [start]
    index = {start: 0}
    links = []
    for site in states:
        for b, delta in boundary.EDGES[site[0]]:
            other = turn(site, b, delta, accepts)
            if other not in index:
                index[other] = len(states)
                states.append(other)
            links.append(index[other])
    port, key, sign = map(np.array, zip(*states, strict=True))
    n = len(states)
    size = n//12
    if not np.all(np.bincount(port, minlength=12) == size):
        raise ArithmeticError("Unbalanced port populations")
    a, b = np.repeat(np.arange(n), 5), np.array(links)
    adjacency = sparse.csr_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    if (adjacency-adjacency.T).nnz or adjacency.nnz != 5*n:
        raise ArithmeticError("Broken inverse")
    diag = 5*motion.RATE+charge*motion.DRESS*LENGTH[root, port]
    h = (sparse.diags(diag)-motion.RATE*adjacency).tocsr()
    bank = Bank(root, charge, port, key, sign, a[a < b], b[a < b], h, size)
    base = motion.generator(np.zeros(6), root, charge).real
    if np.max(abs(h @ bank.lift(np.eye(12))-bank.lift(base))) > 1e-12:
        raise ArithmeticError("Lost port response")
    return bank


def release(bank, stop):
    """Launch at the origin with a sharp counter. Compare terminal pointer records."""
    initial = np.zeros(len(bank.port))
    initial[0] = 1.
    final = expm_multiply((-1j*stop)*bank.h, initial)
    prob = abs(final)**2
    if abs(prob.sum()-1) > 1e-10:
        raise ArithmeticError("Lost probability")
    x = bank.coordinates()
    return dict(stop=stop, reflected=float(prob[bank.sign < 0].sum()),
                returned=float(prob[np.all(bank.key == 0, axis=1)].sum()),
                spread=float(prob @ (x*x).sum(axis=1)))


def moving(bank, pitch=.12):
    """Change the pointer phase and compare the two work calculations on this bank."""
    values, w = motion.minimum(bank.root, bank.charge)
    base = bank.lift(w)
    x = bank.coordinates()
    axis = axes.RAYS[bank.root]
    slopes = []
    transverse = np.eye(3)[np.argmin(abs(axis))]
    transverse = transverse-(transverse @ axis)*axis
    transverse /= np.linalg.norm(transverse)
    for unit in (axis, transverse, np.cross(axis, transverse)):
        q = unit*pitch
        psi = base*np.exp(1j*(x @ q))
        rise = np.vdot(psi, bank.h @ psi).real-values[0]
        a, b = bank.left, bank.right
        check = 2*motion.RATE*np.sum(base[a]*base[b]*(1-np.cos((x[a]-x[b]) @ q)))
        if abs(rise-check) > 1e-11:
            raise ArithmeticError("Incorrect energy of phase step")
        slopes.append(float(2*rise/pitch**2))
    return slopes


if __name__ == "__main__":
    for r in (1, 1.5, 2):
        test = build(r)
        print(r, test.size, np.sum(test.sign[test.left] != test.sign[test.right]),
              moving(test), release(test, 1), release(test, 2), flush=True)
