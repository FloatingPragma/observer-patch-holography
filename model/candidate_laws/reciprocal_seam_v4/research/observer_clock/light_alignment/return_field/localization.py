"""Bounds from reciprocal adjacency alone, for arbitrary field and label transport."""

import networkx as nx
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from ..mobile.bounds import TICKS


def ground(live, lower):
    """Certify a scalar lower bound below pi/4, using only integer ratios."""
    sites = sorted(live)
    lap = nx.laplacian_matrix(live, nodelist=sites)
    rate = 785398*TICKS//10**6
    op = (rate/TICKS)*lap+diags(lower/TICKS-.147)
    trial = splu(op.tocsc()).solve(np.ones(len(live)))
    if not np.all(np.isfinite(trial) & (trial > 0)):
        raise ValueError("Check the proposed scalar floor")
    v = dict(zip(sites, [max(1, round(float(x)*10**12)) for x in trial], strict=True))
    return min(int(w)+rate*sum(v[x]-v[y] for y in live[x])//v[x]
               for x, w in zip(sites, lower, strict=True))


def leakage(live, lower, subset, credit, steps=360):
    """Positive polynomial upper bound on the compressed heat kernel at steps/8."""
    scale = 10**8
    if not (0 < credit < TICKS and max(dict(live.degree).values()) <= 3
            and np.all((0 <= lower) & (lower < TICKS)) and TICKS % scale == 0):
        raise ValueError("Review heat comparison or integer scale")
    sites = sorted(live)
    adj = nx.adjacency_matrix(live, nodelist=sites, dtype=np.int64)
    diag = 3*scale-(lower-credit)//(TICKS//scale)-78539816*adj.sum(axis=1)
    if not np.all(diag >= 0):
        raise ValueError("Negative comparison coefficient")
    mat = 78539817*adj.tocsr()
    mat.setdiag(diag)
    largest = int(max(mat.sum(axis=1)))

    def step(v):
        if largest*int(v.max())+scale >= 2**62:
            raise OverflowError("Use wider heat bounds")
        return (mat @ v+scale-1)//scale

    test = np.array([x in subset for x in sites])
    if not test.any():
        raise ValueError("Empty position test")
    v = test.astype(np.int64)*scale
    for _ in range(steps):
        b = step(v)
        bb = step(b)
        if max(int(x.max()) for x in (v, b, bb)) >= 2**56:
            raise OverflowError("Use wider polynomial bounds")
        v = (49*v+2*b+bb+63)//64
    return int(max(v[test]))/scale
