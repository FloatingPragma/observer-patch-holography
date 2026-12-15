"""Interfere the local return of the emitted lower with storage at its donor."""

from math import asin, atan2, log, pi, sqrt

import numpy as np
from scipy.stats import binom

from ..native_pairs.clocks import WAITS
from .words import Book

DELAYS = 320
OFFSETS = (0, *WAITS)
SETTINGS = np.array([1., -1., 1j, -1j])


def branches(size, f, delta=0., **settings):
    """Split at R while A0 is empty. Evolve each sector including all the B stocks."""
    arms = []
    for added in (0, 1):
        book = Book(size, added)
        h = book.generator(f, **settings).toarray()
        word = sum(3 << (4*j+2) for j in range(size-1))+added
        e, v = np.linalg.eigh(h)
        arms.append((book, e+delta*added, v, v[book.labels[word]].conj()))
    return arms


def rates(size, f, *, copied=False, turn=1, **settings):
    """Four settings of the last R to A0 comparison. Include the double and empty."""
    t = np.add.outer(OFFSETS, np.arange(DELAYS+1)).ravel()
    (a, ea, va, xa), (b, eb, vb, xb) = branches(size, f, **settings)
    x = (np.exp(-1j*np.outer(t, ea))*xa) @ va.T
    y = (np.exp(-1j*np.outer(t, eb))*xb) @ vb.T
    free = a.occupied[:, 0] == 0
    stay = np.sum(abs(x[:, ~free])**2, axis=1)/2
    arm = x[:, free]
    if abs(abs(turn)-1) > 1e-10:
        raise ValueError("This projection requires a scalar return")
    other = turn*y[:, b.labels[a.words[free]+1]]
    if copied:
        p = np.repeat(((abs(arm)**2+abs(other)**2).sum(axis=1)/4)[:, None], 4, axis=1)
    else:
        p = np.stack([np.sum(abs(arm+s*other)**2, axis=1)/4 for s in SETTINGS], axis=1)
    p += stay[:, None]
    weights = binom.pmf(np.arange(DELAYS+1), DELAYS, .5)
    averaged = np.einsum("ijk,j->ik", p.reshape(len(OFFSETS), -1, 4), weights)
    if np.min(averaged) < 0 or np.max(averaged) > 1:
        raise ValueError("Invalid donor counts")
    return averaged


def line(hits, trials, error):
    """Phase relative to the zero-offset bank. No fitted moving frequencies."""
    z = (hits[:, 0]-hits[:, 1]+1j*(hits[:, 2]-hits[:, 3]))/trials
    radius = 2*sqrt(2)*error
    if min(abs(z)) <= radius or np.ptp(abs(z)) > 2*radius:
        raise ValueError("Missing or split return")
    lo, hi = -pi/2, pi/2
    for t, u in zip(WAITS, z[1:], strict=True):
        w = u*z[0].conjugate()
        angle = atan2(w.imag, w.real)
        span = asin(radius/abs(u))+asin(radius/abs(z[0]))
        if (hi-lo)*t+2*span >= 2*pi:
            raise ValueError("Unresolved clock winding")
        j = round(((lo+hi)*t/2-angle)/(2*pi))
        lo = max(lo, (angle+2*pi*j-span)/t)
        hi = min(hi, (angle+2*pi*j+span)/t)
        if lo > hi:
            raise ValueError("Clock disagreement")
    return lo, hi


def sample(trials=4_000_000, seed=1033, **settings):
    rng = np.random.default_rng(seed)
    count = 2*2*len(OFFSETS)*len(SETTINGS)
    error = sqrt(log(2*count/.01)/(2*trials))+1e-6
    rows = []
    for f in (0, -1):
        for size in (2, 3):
            p = rates(size, f, **settings)
            k = rng.binomial(trials, p)
            rows.append(dict(size=size, field=f, price=line(k, trials, error), hits=k.tolist()))
    return dict(seed=seed, trials=trials, rates=count, error=error, rows=rows)


def controls(f):
    from .spin_plan import inputs

    a, b, prep = inputs()
    full = np.vdot(a, b[prep["turn"]])
    direct = rates(2, f)
    turned = rates(2, f, turn=full)
    copied = rates(2, f, copied=True)
    under = rates(2, f, short=1)
    return dict(inversion=float(np.max(abs(direct[:, [1, 0, 3, 2]]-turned))),
                difference=float(np.max(abs(direct-turned))),
                copy=float(np.max(abs(copied[:, ::2]-copied[:, 1::2]))),
                short=float(np.max(abs(direct-under))))
