"""The fixed path sector of a symmetric quadratic energy interaction."""

from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.sparse import csr_matrix, diags, eye, kron

from ...law import Law
from ..law import ORDER, charges, prices


G = np.array([[1., 1/3, 0.], [1/3, 1., 1/3], [0., 1/3, 1.]])
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])


@dataclass(frozen=True)
class Repair:
    coupling: float = 1/256
    branch: str = "electric"

    def __post_init__(self):
        if not isfinite(self.coupling) or self.branch not in ("global", "electric"):
            raise ValueError("Need a finite coupling and a neutral fifth component")


def strengths(magnitude=2):
    if magnitude not in (2, 3):
        raise ValueError("This comparison uses counter two or three")
    return tuple(magnitude*m for m, number in Law().blocks().values() for _ in range(number))


def separate(t, m):
    """Split the Wilson generator equally between the ends of each contact."""
    k = np.kron(t, Z) + m*np.kron(np.eye(3), X)
    sites = np.arange(6)//2
    return tuple((k*(sites == x) + (sites[:, None] == x)*k)/2 for x in range(3))


def embed(a, j, count):
    return kron(kron(eye(6**j), csr_matrix(a), format="csr"), eye(6**(count-1-j)), format="csr")


def link_costs(branch, count):
    """Incoming minus outgoing at each home equals its charge, modulo 13."""
    sites = np.indices((6,)*count).reshape(count, -1)//2
    p = np.asarray(charges(branch)[:count])
    left = -(p @ (sites == 0))
    right = p @ (sites == 2)
    if np.any((left-right-p @ (sites == 1)) % ORDER):
        raise ValueError("No matching flux word")
    f, g = prices()[left % ORDER]/2, prices()[right % ORDER]/2
    return (diags(f), diags(f+g), diags(g))


def generator(t, repair=Repair(), *, control=None, probe=True):
    """Three homes, four source occupations and optional probe, one spin each."""
    if (t.shape != (3, 3) or np.any(~np.isfinite(t)) or not np.isrealobj(t)
            or not np.array_equal(t, t.T) or t[0, 2] != 0):
        raise ValueError("Choose real axes on an open path")
    count = 5 if probe else 4
    accumulated = [a.tocsr() for a in link_costs(repair.branch, count)]
    ordered = csr_matrix(accumulated[0].shape)
    scales = strengths() if control is None else tuple(control)
    if len(scales) != 5 or not all(isfinite(x) for x in scales):
        raise ValueError("Need one finite exchange per component")
    for j, m in enumerate(scales[:count]):
        terms = [embed(a, j, count) for a in separate(t, m)]
        if repair.coupling:
            for x, a in enumerate(terms):
                for y, k in enumerate(G[x]):
                    if k:
                        ordered += k*(a @ accumulated[y])
        accumulated = [a+b for a, b in zip(accumulated, terms, strict=True)]
    return (sum(accumulated) - (repair.coupling/2)*(ordered+ordered.T)).tocsr()
