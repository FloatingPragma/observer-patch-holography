"""Derive the price from five consecutive turns and check the common eigenspace."""

from itertools import combinations
from math import asin, log, sqrt

import numpy as np

from ...dynamics import RATE
from ..charged_words.words import N, certificate, group
from ..internal_charge.balance import clock
from . import law

PRIME = 41


def physical():
    """For each fivefold port select the lift whose fifth power is the central action."""
    w = group()
    out = []
    for j in w.vertices:
        choices = (j, w.table[w.central, j])
        hit = []
        for k in choices:
            product = w.unit
            for _ in range(5):
                product = w.table[product, k]
            if product == w.central:
                hit.append(k)
        if len(hit) != 1:
            raise ValueError("A fivefold port lost its unique full turn")
        out.append(int(hit[0]))
    return out


def rank(a):
    a = a.copy() % PRIME
    row = 0
    for j in range(a.shape[1]):
        hits = np.flatnonzero(a[row:, j])
        if not len(hits):
            continue
        i = row+hits[0]
        a[[row, i]] = a[[i, row]]
        a[row] = (a[row]*pow(int(a[row, j]), -1, PRIME)) % PRIME
        a[row+1:] = (a[row+1:]-a[row+1:, j:j+1]*a[row]) % PRIME
        row += 1
    return row


def exact():
    """An integer witness for every nonopposite pair of the twelve directions."""
    w = group()
    certificate()
    # Image of i is 9 and image of sqrt(5) is 13 in F_41.
    assert (9*9+1) % PRIME == (13*13-5) % PRIME == 0
    orbit = 2*law.cosets(1)
    if not np.all(np.isin(orbit, [0, 1, -1, 1j, -1j])):
        raise ValueError("A right orbit has unexpected coefficients")
    q = orbit.real.astype(int)+9*orbit.imag.astype(int)
    adjoint = orbit.real.astype(int).T-9*orbit.imag.astype(int).T
    assert np.all((adjoint @ q-4*np.eye(30, dtype=int)) % PRIME == 0)
    # Twice the sum with the inverse minus (1+sqrt(5)) I.
    moves = [w.left(k) for k in physical()]
    rows = [adjoint @ (2*(p+p.T)-14*np.eye(N, dtype=int)) @ q for p in moves]
    ordinary = opposite = 0
    for i, j in combinations(range(12), 2):
        if np.array_equal(moves[i], moves[j].T):
            opposite += 1
            continue
        if rank(np.vstack([rows[i], rows[j]])) != 28:
            raise ValueError("The pair did not bound the common multiplicity by two")
        ordinary += 1
    return dict(pairs=ordinary, opposite=opposite, rank=28)


def audit():
    w = group()
    lifts = physical()
    v = law.cosets(1)
    prices = np.array([np.eye(len(v.T))-v.conj().T @ (w.left(k)+w.left(k).T) @ v/2
                       for k in lifts])
    # Each complete reciprocal comparison contains both senses of the turn.
    c = (1+sqrt(5))/4
    x = law.light()
    err = max(np.linalg.norm(p @ x-(1-c)*x) for p in prices)
    native = np.mean([w.charts[k][3:, 3:] for k in lifts], axis=0)
    origin = np.linalg.eigvalsh(np.eye(N)-w.z @ w.total/12)
    return dict(**exact(), turn_error=float(err), right=group().audit(1),
                spatial_trace=float(np.trace(x.conj().T @ law.book()[1][0] @ x).real),
                weak_trace=float(np.trace(w.charts[w.vertices[0]][3:, 3:]).real),
                weak_price=float(RATE*np.linalg.eigvalsh(np.eye(2)-native)[0]),
                unrestricted_physical=float(RATE*origin[0]),
                one_axis=int(sum(abs(np.linalg.eigvalsh(prices[0])-(1-c)) < 1e-10)))


def sample(trials=2_000_000, seed=661, risk=.01):
    """Measure the difference port against idle without any energy exposure."""
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    w = group()
    v, flags = w.prepare(1)
    probs = [np.linalg.norm(v-w.left(k) @ v)**2/4 for k in physical()]
    rng = np.random.default_rng(seed)
    hit = rng.binomial(trials, [*probs, clock()[1][1]])
    error = sqrt(log(26/risk)/(2*trials))+1e-10
    price = []
    for s in (-1, 1):
        p = np.clip(hit/trials+s*error, 0, 1)
        price.append(float(2*p[:-1].mean()*asin(sqrt(p[-1]))))
    return dict(trials=trials, seed=seed, risk=risk, hits=hit.tolist(), error=error,
                interval=price, single_filter=flags)
