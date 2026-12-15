"""Measure the active receiver by local work switches and an exterior colour probe."""

from itertools import product

import numpy as np

from ..balanced_tip import charge
from ..port_motion import exterior
from . import reader

Z = np.diag(np.repeat([1., -1.], 12))


def instruments(links):
    """One uniformly selected comparison for each measurement bank."""
    p = []
    for j in range(3):
        q = np.eye(72)[24*j:24*j+24]
        swap = np.kron([[0., 1.], [1., 0.]], links/5)
        hand = 1 if j != 1 else -1
        # A measures the difference. B measures the sum with a negative coefficient.
        p.append(q.T @ ((np.eye(24)-hand*swap)/24) @ q)
        p.append(q[12:].T @ q[12:]/12)
        if j != 2:
            next_bank = np.eye(72)[24*j+24:24*j+48]
            for sign in (1, -1):
                u = q+sign*hand*Z @ next_bank
                p.append(u.T @ u/48)
    return np.array(p)


def weights(g, z):
    return np.array([24*g, 108*z, 24*g, -24*g, -24*g, -108*z, 24*g, -24*g, 24*g, 108*z])


def work(p, x, y, rng, calibration):
    """Subtract the full moving blank including both bridges."""
    blank = x @ x.conj().T
    full = blank+y @ y.conj().T
    rates = np.einsum("ijk,lkj->li", p, np.array([blank, full])).real
    counts = rng.binomial(reader.TRIALS, rates)
    delta = (counts[1]-counts[0])/reader.TRIALS
    lo, hi = [], []
    for g, z in product(calibration["gain"], calibration["unit"]):
        w = weights(g, z)
        e = 2*reader.ERROR*np.sum(abs(w))+1e-8
        lo.append(float(delta @ w-e))
        hi.append(float(delta @ w+e))
    return dict(counts=counts.tolist(), price=(min(lo), max(hi)))


def probe(x, y, side, rng, unit):
    """One uniformly sampled outer bearing and its two seats. Keep possible doubles."""
    angles = [charge.phase(0, (2*side-1)*3*j) for j in range(3)]
    p, samples = [], []
    for j in (*range(12), *range(48, 60)):
        a, b = (s[[j, j+12]] for s in (x, y))
        d = a @ a.conj().T
        u = b @ b.conj().T
        p.append([np.trace(k).real/2 for k in (d, d+u)])
        q = [exterior.distribution(d, v) for v in (0*u, u)]
        samples.append(np.array(q) @ charge.fringes(angles))
    n = reader.TRIALS
    seats = rng.binomial(n, np.mean(p, axis=0))
    k = rng.binomial(n, np.mean(samples, axis=0))
    excess = 48*(seats[1]-seats[0])/n
    interval = (excess-96*reader.ERROR, excess+96*reader.ERROR)
    if interval[0] <= 0:
        raise ValueError("Unresolved charge denominator")
    response = charge.divide(exterior.reading(k, trials=n), unit)
    return dict(occupied=seats.tolist(), probe=k.tolist(), excess=interval,
                charge=charge.divide(tuple(24*t for t in response), interval))
