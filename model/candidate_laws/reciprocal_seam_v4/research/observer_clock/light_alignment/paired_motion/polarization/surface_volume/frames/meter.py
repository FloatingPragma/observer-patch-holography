"""Estimate the rest price, offset and imbalance from two moving rail probes."""

from itertools import product
from math import comb

import numpy as np
from scipy.fft import dct

from ...fixed_fork import fork

STOP = 24
NODES = 1024
TRIALS = 2**44
RISK = 2e-6
BAND = 1.2
ROUND = 2e-8
PAD = np.sqrt(np.log(2/RISK)/(2*TRIALS))+ROUND


def probes(bank):
    ports = bank.original
    centre, = np.flatnonzero(ports.reports == 5854)
    n = len(ports.reports)
    adjacent = ports.targets[:n] % n
    first = np.zeros(n)
    first[centre] = 1.
    first[adjacent[centre]] = -1./len(ports.weights)
    inside = np.arange(n) == centre
    for _ in range(3):
        inside |= np.any(inside[adjacent], axis=1)
    second = inside*np.sign(ports.positions[:, 1]-ports.positions[centre, 1])
    packets = []
    for v in (first, second):
        if abs(sum(v)) > 1e-12 or not np.linalg.norm(v):
            raise ValueError("Check cancellation of the resting charge")
        packets.append(bank.column(v/np.linalg.norm(v)))
    return np.column_stack(packets)


def moments(q, columns, bound, nodes=NODES):
    """Spectral weights as Chebyshev moments of 2QQ*/bound²−1."""
    adj = q.conj().T.tocsr()

    def scale(u):
        return (2/bound**2)*(q @ (adj @ u))-u

    prev = columns
    wave = scale(prev)
    out = np.empty((nodes, columns.shape[1]))

    def dot(x, y):
        return np.einsum("ij,ij->j", x.conj(), y).real

    out[0] = dot(prev, prev)
    np.testing.assert_allclose(out[0], 1., atol=1e-12, rtol=0)
    first = dot(prev, wave)
    for i in range(1, nodes, 2):
        out[i] = 2*dot(prev, wave)-first
        if i+1 < nodes:
            out[i+1] = 2*dot(wave, wave)-1
        if i+2 < nodes:
            prev, wave = wave, 2*scale(wave)-prev
    if np.max(abs(out)) > 1+1e-10:
        raise ValueError("Invalid spectral moment")
    return out


def weights(mus):
    return dct(mus, type=3, axis=0)/len(mus)


def nodes(bound, count=NODES):
    return bound*np.cos(np.pi*(np.arange(count)+.5)/(2*count))


def price_table(bound, short=False, shift=0.):
    """Independently evolve the two occupied seats of each singular fork."""
    links, gain = fork.capacity(bound)
    tree = fork.Fork(links-int(short), None)
    arms = np.array([tree.modes(gain, s, shift) for s in nodes(bound)])
    values, u = np.linalg.eigh(arms[:, 1:3, 1:3])
    prices = np.column_stack((arms[:, 3, 3].real, arms[:, 0, 0].real))-values[:, :1]
    if np.max(abs(prices)) > BAND:
        raise ValueError("Outside calibrated phase range")
    # Positive vacancy on A or B and the complementary occupied fraction.
    return prices, abs(u[:, :, ::-1])**2


def records(mus, table, rng):
    """Each rail has a reported addition and a reported removal on separate copies."""
    prices, probabilities = table
    w = weights(mus)
    # Inversion of all retained signs interchanges Q and Q*. Both probes
    # are invariant under it, so the two rails have the same singular weights.
    launch = np.einsum("ij,ikl->jkl", w, probabilities)
    phases = np.sin(prices[:, :, None]*np.arange(1, STOP+1))
    odd = np.einsum("ij,ikl,ilt->jklt", w, probabilities, phases)
    rates = np.concatenate((launch[..., None], (1+odd)/2), axis=-1)
    if rates.min() < 0 or rates.max() > 1:
        raise ValueError("Inspect the charge preparation")
    hits = rng.binomial(TRIALS, rates)
    if np.max(abs(hits/TRIALS-rates)) > PAD:
        raise ValueError("Charge records exceed sampling allowance")
    return hits


def sine_coefficients():
    # Termwise derivative of x² = sum_n 2 (2 sin(x/2))^(2n)/(n² C(2n,n)).
    power = np.ones(1)
    first = np.zeros(2*STOP+1)
    for n in range(1, STOP+1):
        a = 4**n/(2*n*comb(2*n, n))
        first[STOP-n:STOP+n+1] += a*np.convolve(power, [-.5, 0., .5])
        power = np.convolve(power, [-.25, .5, -.25])
    return 2*first[STOP+1:]


def decode(hits):
    """Only seat and sine counts enter. No energy, routes or spectral weights."""
    hits = np.asarray(hits)
    if hits.shape != (2, 2, 2, STOP+1) or np.any((hits < 0) | (hits > TRIALS)):
        raise ValueError("Incomplete local meter")
    readings = hits/TRIALS
    a = sine_coefficients()
    x = np.sin(BAND/2)**2
    eps = 2*PAD*np.linalg.norm(a, 1)+x**STOP/(1-x)
    first = (2*readings[..., 1:]-1) @ a
    paid = first[:, :, 0]-first[:, :, 1]
    offset = paid.mean(axis=1)
    split = (paid[:, 1]-paid[:, 0])/2
    imbalance = readings[:, :, 0, 0]-readings[:, :, 1, 0]
    contrast = (imbalance[:, 1]-imbalance[:, 0])/2
    if abs(contrast[1]-contrast[0]) <= 4*PAD:
        raise ValueError("Moving probes do not separate the electric costs")
    if np.ptp(offset) > 4*eps or np.max(abs(imbalance.sum(axis=1))) > 4*PAD:
        raise ValueError("Rail or reference mismatch")
    lo, hi = max(offset)-2*eps, min(offset)+2*eps
    extremes = []
    for signs in product((-1, 1), repeat=4):
        left, right = contrast+2*PAD*np.array(signs[:2])
        y, z = split+2*eps*np.array(signs[2:])
        delta = (z-y)/(right-left)
        m = y-left*delta
        extremes.append([m, delta, m+delta])
    limits = np.array([np.min(extremes, axis=0), np.max(extremes, axis=0)]).T
    m, delta, base = limits
    return dict(contrast=contrast, paid=paid, first_error=eps, offset=np.array([lo, hi]),
                bias=m, imbalance=delta, add=base+[lo, hi], hole=base-[hi, lo])


def scan(bank, homes):
    q = bank.ports.operator()
    v = probes(bank)
    f = len(bank.frames)
    n = len(bank.ports.reports)
    swap = np.arange(2*bank.size).reshape(2, f, n)[:, ::-1].ravel()
    if np.max(abs(q[swap][:, swap]-q.conj().T)) > 1e-12 or np.max(abs(v[swap]-v)) > 1e-12:
        raise ValueError("The A and B comparisons use different weights")
    mus = moments(q, v, bank.ports.limit)
    output = {home: {} for home in homes}
    for i, (name, short, shift) in enumerate((
            ("balanced", False, 0.), ("offset", False, 1/fork.UNIT), ("short", True, 0.))):
        table = price_table(bank.ports.limit, short, shift)
        for home in homes:
            rng = np.random.default_rng([2026120202, home, 23, i])
            hits = records(mus, table, rng)
            output[home][name] = dict(hits=hits, result=decode(hits))
    return output
