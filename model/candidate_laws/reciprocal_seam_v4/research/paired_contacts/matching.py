"""Lift one registered matching using the same six return comparisons."""

import numpy as np
from scipy.sparse import eye, kron
from scipy.sparse.linalg import expm_multiply

from ...dynamics import RATE
from ..internal_charge.contacts import REST, SITES, comparison, port
from .release import exchange


def orientation(s, k):
    left, right = (s.owners.index(a) for a in s.edges[k])
    return np.array([1 if w[left] >= w[right] else -1 for w in s.words])


def operators(s, active):
    """First and second follow registration order. Fixed orbits take the plus sign."""
    ident = np.eye(len(s.words))
    k = active[0]
    perm = s.swaps[k]
    signs = np.where(perm == np.arange(len(perm)), 1., -1j*orientation(s, k))
    local = signs[:, None]*ident[perm]
    if len(active) == 1:
        return local, ident
    other = active[1]
    return local*orientation(s, other)[None, :], ident[s.swaps[other]]


def layer(s, active):
    local, control = operators(s, active)
    one = eye(2*SITES, format="csr")
    paths = [exchange(local, control, one)]*3
    paths.extend(exchange(local, control, comparison(j, np.zeros(SITES))) for j in range(3))
    return (kron(s._generator(active), one, format="csr") +
            RATE*(6*eye(len(s.words)*2*SITES, format="csr")-sum(paths)))


def embed(s, q=REST):
    return np.kron(np.eye(len(s.words)), port(q)[:2*SITES, :2])


def propagate(s, counts, q=REST):
    """Keep both spin inputs, the entire address record and its known idle phase."""
    if counts < 0:
        raise ValueError("Use nonnegative exposure counts")
    v = embed(s, q)
    sequence = [layer(s, a) for a in s.layers]
    for i in range(counts):
        v = expm_multiply(-1j*sequence[i % len(sequence)], v)
    return np.exp(6j*RATE*counts)*v
