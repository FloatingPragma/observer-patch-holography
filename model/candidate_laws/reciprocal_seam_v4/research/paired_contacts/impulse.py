"""Calibrate inertia by a weak twist and two readings of the second exchange."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags

from ..contact_order.impulse import DELAY, LOOPS, read
from ..internal_charge.contacts import REST, SITES, shift
from . import fringes
from .release import Release, detector


def measure(axis, *, fork=True, full=False, hole=False):
    a = fringes.angle(fringes.fringe(Release(fork=fork, full=full), REST)[0])
    rows = []
    for theta in (1/128, 1/64):
        phase = np.zeros((3, SITES))
        phase[axis] = theta
        walk = diags(np.exp(1j*phase[axis])) @ shift(axis)
        path = (walk**LOOPS)[0, 0]
        s = Release(fork=fork, full=full, phase=phase)
        w = detector(s, REST, a)
        h = w.conj().T @ (s.h @ w)
        if np.linalg.norm(s.h @ w-w @ h) > 1e-10:
            raise ValueError("The light input leaks")
        v = expm(-1j*DELAY*h)
        # One spin port at random. The reference occupies both lower slots.
        row = [abs(1-1j*path)**2/4]
        for out in (w @ v, w @ (v @ v)):
            other = w[:, :2] if hole else w[:, 2:]
            p = abs(other.conj().T @ out)**2
            changed = p[:, [3]] if hole else p[:, [0, 2, 3]]
            row.extend([p[:, 2:].sum()/2, changed.sum()/2])
        rows.append(row)
    return np.array(rows)


def sample(trials=100_000_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    p = measure(0)
    guard = 1e-10
    fit = read(p, guard)
    error = sqrt(log(2*p.size/risk)/(2*trials))+guard
    hits = np.random.default_rng(seed).binomial(trials, p)
    return dict(seed=seed, trials=trials, risk=risk, rates=p.tolist(), hits=hits.tolist(),
                ideal=fit, sampled=read(hits/trials, error))
