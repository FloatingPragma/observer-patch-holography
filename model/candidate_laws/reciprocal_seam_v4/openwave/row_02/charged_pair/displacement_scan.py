"""Audit charge pulses on all stationary lines, including every neutral inventory."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm, schur

from ....dynamics import RATE
from . import companion


def spectrum(generators):
    """Check all sweep lines and compute the mean incident price on each."""
    a, b = [expm(-1j*h) for h in generators]
    u = b @ a
    tri, v = schur(u, output="complex")
    w = np.angle(np.conj(tri.diagonal()))
    if (np.linalg.norm(u-(v*np.exp(-1j*w)) @ v.conj().T) > 1e-11
            or np.linalg.norm(v.conj().T @ v-np.eye(len(v))) > 1e-11):
        raise ValueError("Unresolved stationary basis")
    h = (generators[0]+a.conj().T@generators[1]@a)/2
    cost = np.sum(v.conj()*(h@v), axis=0).real
    return w, v, cost, u


def blocks():
    """Three mobile uppers and one at the donor. Use the actual seat order."""
    index = companion.bank(4)
    one = np.array([j for (i, u), j in index.items() if 8 in u])
    flip = np.array([index[i, tuple(k for k in range(9) if k != i and k not in u)]
                     for i, u in index if 8 in u])
    pos = np.array([i for i, _ in index])
    embed = np.eye(len(index))[:, one]
    tag = sum((pos == i)*companion.exchange(index, i ^ 1, 8) for i in range(8))
    # With one charge skipped, sum all 21 transpositions on the remaining arm.
    total = np.zeros((280, 280))
    for j, k in combinations(range(7), 2):
        order = sum((pos == i)*companion.exchange(index, j+(j >= i), k+(k >= i))
                    for i in range(8))
        total += embed[order[one]]
    moves = [embed[companion.exchange(index, j, j+1)[one]] for j in range(7)]
    return pos[one], total, moves, embed[tag[one]], embed[tag[flip]]


def survey(setup, f):
    pos, total, moves, same, cross = setup
    price = np.diag((2*(pos % 2)-1)*(2*f+3)/72)
    h = [price+RATE*sum(np.eye(280)-s for s in moves[p::2]) for p in (0, 1)]
    w, v, cost, u = spectrum(h)
    residual = np.linalg.norm(u@v-v*np.exp(-1j*w))
    chord = abs(np.exp(1j*w[:, None])-np.exp(1j*w))+np.eye(len(w))
    assert residual < 1e-11 and chord.min() > 2.2e-7

    def diag(a):
        return np.sum(v.conj()*(a@v), axis=0)

    t = diag(total).real.round().astype(int)
    assert np.linalg.norm(total@v-v*t) < 1e-5
    strength = (1-diag(same).real+abs(diag(cross)))/2
    delta = np.angle(np.exp(1j*(w[:, None]-w)))
    changes = [abs(v.conj().T@(np.exp(1j*k*(pos//2))[:, None]*v))**2 for k in (.1, -.1)]
    good = (cost[:, None] < cost-.10) & (delta < -.11) & (delta > -1.36)
    best = (np.minimum(*changes)*good).max(axis=0)
    minima = []
    for label, dimension in zip((21, 14, 9, 6), (8, 48, 112, 112), strict=True):
        group = np.flatnonzero(t == label)
        group = group[np.argsort(cost[group])]
        assert len(group) == dimension
        first = group[0]
        assert cost[group[1]]-cost[first] > .1
        assert min(best[group[1:]]) > .000060
        assert strength[first] < (.572 if label == 21 else .48)
        minima.append(dict(transpositions=label, dimension=dimension,
                           lowest=round(float(cost[first]), 7),
                           odd_limit=round(float(strength[first]), 7)))
    assert np.count_nonzero(best > .000060) == 276
    return dict(field=f, minima=minima, maximum_odd=round(float(max(strength)), 7),
                lower_transitions=276)
