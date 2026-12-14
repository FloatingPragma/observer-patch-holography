"""Measure the curvature of the free charge line from two weak phase steps."""

from math import asin, cos, log, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags

from ..internal_charge.contacts import REST, SITES, port, shift
from ..internal_charge.read import branches
from .guide import Guide

DELAY = 96
LOOPS = 32


def measure(tree, j=0, *, full=True, hole=False, **settings):
    """Retain the return of a calibration path and both occupied banks at each count."""
    reports = []
    signed = settings.get("signed", False)
    for theta in ((1/32, 1/16) if signed else (1/128, 1/64)):
        phase = np.zeros((3, SITES))
        phase[j] = theta
        one = diags(np.exp(1j*phase[j])) @ shift(j)
        loop = (one**(8 if signed else LOOPS))[0, 0]
        s = Guide(tree, full=full, phase=phase, **settings)
        w = port(REST, full)
        h = w.conj().T @ (s.h @ w)
        if np.linalg.norm(s.h @ w-w @ h) > 1e-10:
            raise ValueError("Selected detector leaks")
        u = expm(-1j*(16 if signed else DELAY)*h)
        # One chosen spin of a sum or difference input. The reference
        # occupies both difference modes. All other pitches stay orthogonal.
        row = [abs(1-1j*loop)**2/4]
        for v in (u, u @ u):
            # A fair coin selects one of the two output spin ports on each copy.
            out = v[:2] if hole else v[2:]
            p = abs(out)**2
            changed = p[:, [3]] if hole else p[:, [0, 2, 3]]
            row.extend([p[:, 2:].sum()/2, changed.sum()/2])
        reports.append(row)
    return np.array(reports)


def read(reports, error, *, hole=False, signed=False):
    """The two independent variables are the measured squared pitches."""
    p = np.asarray(reports)
    if p.shape != (2, 5) or not 0 < error < .1 or not np.all((-error <= p) & (p <= 1+error)):
        raise ValueError("Need the twist and two occupancy comparisons per setting")
    bands = []
    delay, loops = (16, 8) if signed else (DELAY, LOOPS)
    for row in p:
        if not .5+error < row[0] < 1-error:
            raise ValueError("Unresolved path")
        x = tuple(2*(1-cos(asin(2*(row[0]+e)-1)/loops)) for e in (-error, error))
        prob = (-2 if hole else 2)*(row[2::2]-row[1::2])
        w = branches(prob, 4*error)[0]
        bands.append((x, tuple((b/delay)**2 for b in w)))
    (x, y), (a, b) = bands
    if a[0] <= x[1] or b[0] <= y[1]:
        raise ValueError("Pitches or frequencies coincide")
    v2 = (b[0]-y[1])/(a[1]-x[0]), (b[1]-y[0])/(a[0]-x[1])
    d2 = y[0]-x[1]*v2[1], y[1]-x[0]*v2[0]
    if d2[1] < 0:
        raise ValueError("Negative squared offset")
    d = sqrt(max(0., d2[0])), sqrt(d2[1])
    return dict(energy=d, speed=tuple(map(sqrt, v2)), inertia=(d[0]/v2[1], d[1]/v2[0]))


def sample(tree, trials=2_000_000, seed=311, risk=.01, *, signed=False):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    table = measure(tree, signed=signed)
    guard = 1e-10
    fit = read(table, guard, signed=signed)
    error = sqrt(log(2*table.size/risk)/(2*trials))+guard
    hits = np.random.default_rng(seed).binomial(trials, np.clip(table, 0., 1.))
    return dict(hits=hits.tolist(), rates=table.tolist(), trials=trials, seed=seed, risk=risk,
                ideal=fit, sampled=read(hits/trials, error, signed=signed))
