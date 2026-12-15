"""Compare the quadrature on a registered matching with and without a route reversal."""

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from .probe import quadrature


def orders(s, k, row, partner):
    """The actual registered orbit with all charges and the other addressing fields held."""
    pair = [row, partner]
    f = np.array([s.fluxes[j][k] for j in pair])
    d = np.diag(f**2/PHASE_DENOMINATOR)
    active = expm(-1j*(d+RATE*np.array([[1., -1.], [-1., 1.]])))
    wait = np.diag(np.exp(-1j*d.diagonal()))
    return wait @ active, active @ wait


def surcharge(s, active, sign):
    """The two address signs use the first endpoint's larger stock label first."""
    cost = np.zeros((len(s.words), len(s.words)), complex)
    for k in active:
        a = s.owners.index(s.edges[k][0])
        b = s.owners.index(s.edges[k][1])
        for r, w in enumerate(s.words):
            if w[a] < w[b]:
                continue
            if w[a] == w[b]:
                cost[r, r] += RATE
                continue
            other = s.swaps[k, r]
            h = quadrature(orders(s, k, r, other), sign)
            cost[np.ix_([r, other], [r, other])] += RATE*h
    return cost


def layer(s, active, *, echo, sign=1):
    """Return all columns, including the idle phase of each booked comparison."""
    h = s._generator(active)
    plus = h+surcharge(s, active, sign)
    if not echo:
        return expm(-1j*plus)
    minus = h+surcharge(s, active, -sign)
    return expm(-.5j*minus) @ expm(-.5j*plus)


def release(s, n, *, echo=True, sign=1):
    """Undo just the known reference phase. No position or input phase is fitted."""
    if n < 0 or sign not in (-1, 1):
        raise ValueError("Use a nonnegative schedule and a signed route")
    v = np.eye(len(s.words), dtype=complex)
    ops = [np.exp(1j*RATE*len(a))*layer(s, a, echo=echo, sign=sign) for a in s.layers]
    for i in range(n):
        v = ops[i % len(ops)] @ v
    return v
