"""Separate the two launch arms. Price every edge from its enclosed occupation."""

from fractions import Fraction
from itertools import combinations
from operator import index

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from ...dynamics import PHASE_DENOMINATOR, RATE


def matrices(length):
    """Two initially occupied outer leaves. No field on any edge before motion."""
    if index(length) < 1:
        raise ValueError("Use three nonempty arms")
    arms = [list(range(1+j*length, 1+(j+1)*length)) for j in range(3)]
    vertices = range(3*length+1)
    pairs = list(combinations(vertices, 2))
    ids = {p: i for i, p in enumerate(pairs)}
    links = []
    for arm in arms:
        links.extend(zip([0, *arm[:-1]], arm, strict=True))
    start = arms[0][-1], arms[1][-1]
    field, rows, cols, signs = [], [], [], []
    for i, pair in enumerate(pairs):
        cost = 0
        for arm in arms:
            excess = 0
            for v in reversed(arm):
                excess += int(v in pair)-int(v in start)
                cost += 9*excess**2
        field.append(cost/PHASE_DENOMINATOR)
        odd = sum(v in arms[2] for v in pair) % 2
        for a, b in links:
            if (a in pair) == (b in pair):
                continue
            j = ids[tuple(sorted(set(pair) ^ {a, b}))]
            rows.append(i)
            cols.append(j)
            signs.append(-1 if odd and a == 0 and b == arms[1][0] else 1)
    adjacency = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(pairs),)*2).tocsr()
    twist = coo_matrix((signs, (rows, cols)), shape=adjacency.shape).tocsr()
    base = diags(np.asarray(field)+RATE*np.asarray(adjacency.sum(axis=1)).ravel())
    return pairs, links, base-RATE*adjacency, base-RATE*twist


def least(h):
    if h.shape[0] <= 24:
        return float(np.linalg.eigvalsh(h.toarray())[0])
    # Include both reflection sectors in the starting direction.
    x = np.random.default_rng(625).normal(size=h.shape[0])
    d, v = eigsh(h, k=1, which="SA", v0=x, tol=1e-12)
    if np.linalg.norm(h @ v-d[0]*v) > 1e-9:
        raise ValueError("Unresolved stationary line")
    return float(d[0])


def bound(length):
    """Upper bound independent of sector diagonalization, with the ordinary field."""
    if index(length) < 1:
        raise ValueError("Use three nonempty arms")
    start = length+1
    g = Fraction(11, 14)
    norm = Fraction(1)
    for k in range(1, start+1):
        gap = Fraction(k, 12)-2*g
        if gap > 6*g:
            norm *= 6*g/gap
    return 2*g*min(norm**2, 24*g/start)


def survey():
    report = []
    for size in (1, 2, 3, 4, 6, 8, 12):
        _, _, a, b = matrices(size)
        singlet, aligned = least(a), least(b)
        report.append(dict(length=size, singlet=singlet, parallel=aligned,
                           shift=aligned-singlet))
    return report
