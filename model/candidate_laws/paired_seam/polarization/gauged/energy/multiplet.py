"""Colour-symmetric orbital subspace. The three fermion species remain distinct."""

from itertools import combinations_with_replacement
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags, eye, kron

from ..law import ORDER, prices
from .law import G, X, Z, strengths


def words(size):
    return np.array(list(combinations_with_replacement(range(size), 3)))


def lift(one, basis):
    """Sum one orbital operator over all three slots in normalized orbit sums."""
    lookup = {tuple(row): i for i, row in enumerate(basis)}
    rows, cols, data = [], [], []
    for j, state in enumerate(basis):
        occ = np.bincount(state, minlength=len(one))
        for b in np.flatnonzero(occ):
            for a in np.flatnonzero(one[:, b]):
                row = state.copy()
                row[np.argmax(row == b)] = a
                rows.append(lookup[tuple(sorted(row))])
                cols.append(j)
                data.append(one[a, b]*sqrt(occ[b]*(occ[a]+int(a != b))))
    return coo_matrix((data, (rows, cols)), shape=(len(basis), len(basis))).tocsr()


def reduced(t, repair, magnitude=2):
    """All spin channels in the supplied transport. Gauss fixes the tree fluxes."""
    if (t.shape not in ((3, 3), (6, 6)) or not np.all(np.isfinite(t))
            or not np.allclose(t, t.conj().T, rtol=0, atol=1e-13)
            or np.any(t[:len(t)//3, 2*len(t)//3:])):
        raise ValueError("Need three homes on an open path")
    t = (t+t.conj().T)/2
    size = 2*len(t)
    basis = words(size)
    sites = np.arange(size)//(size//3)

    def energies(m):
        a = np.kron(t, Z)+m*np.kron(np.eye(len(t)), X)
        return [a*((sites[None, :] == x)*.5+(sites[:, None] == x)*.5) for x in range(3)]

    c = energies(strengths(magnitude)[0])
    w = energies(strengths(magnitude)[3])

    def matter(a, b):
        return (kron(lift(a, basis), eye(size), format="csr")
                + kron(eye(len(basis)), csr_matrix(b), format="csr"))

    m = [matter(a, b) for a, b in zip(c, w, strict=True)]
    q = np.array([3*(sites == x)-np.sum(sites[basis] == x, axis=1)[:, None]
                  for x in (0, 2)]).reshape(2, -1)
    left, right = prices()[q % ORDER]/2 if repair.branch == "electric" else np.zeros_like(q, float)
    f = [diags(v) for v in (left, left+right, right)]
    total = sum(m)+sum(f)
    if repair.coupling:
        ordered = csr_matrix(total.shape)
        for i in range(3):
            for j in range(3):
                if G[i, j]:
                    contraction = matter(c[i] @ c[j], w[i] @ w[j])
                    ordered += G[i, j]*(m[i] @ (m[j]+2*f[j])-contraction)
        total -= (repair.coupling/4)*(ordered+ordered.getH())
    return total.tocsr()


def launch(spins, home, c, w, spin=0):
    """Normalized colour product and weak arm on one common spin axis."""
    size = 6*spins
    base = 2*(home*spins+spin)
    out = np.zeros((len(words(size)), size))
    for j, a in enumerate(words(size)):
        if np.all(a//2 == base//2):
            multiplicity = 1 if a[0] == a[-1] else 3
            out[j, base:base+2] = sqrt(multiplicity)*c**int(sum(a % 2))*np.array([1, w])/4
    return out.ravel()


def detectors(spins):
    """Joint address of all four occupations, summed over spin and parity."""
    size = 6*spins
    basis = words(size)
    colour = basis//(2*spins)
    weak = np.arange(size)//(2*spins)
    return [np.flatnonzero((np.all(colour == x, axis=1)[:, None] & (weak == x)).ravel())
            for x in range(3)]


def spin_launches(home):
    """The four symmetric colour spin states times the two weak spin states."""
    a = words(12)
    columns = np.zeros((len(a), 12, 8))
    for j in np.flatnonzero(np.all(a//4 == home, axis=1)):
        k = int(sum((a[j]//2) % 2))
        orbit = (1, 3, 6)[len(set(a[j]))-1]
        distinct = 1 if k in (0, 3) else 3
        factor = sqrt(orbit/distinct)*(-1)**int(sum(a[j] % 2))/4
        for s in range(2):
            col = 4*home+2*s
            columns[j, col:col+2, 2*k+s] = factor*np.array([1., -1.])
    return columns.reshape(-1, 8)
