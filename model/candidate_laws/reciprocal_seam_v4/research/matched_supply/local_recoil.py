"""Resolve kinetic increments from local occupations after a single whole exchange."""

from math import acos, ceil, log, pi, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from ..open_guide import balance, lane
from . import kinetic_plan
from .closed import Closed
from .complement import prepare

STEP = 1 << 17
TIMES = (0, *(STEP << j for j in range(10)))
FIELDS = (0, -1)
LOW = 1/PHASE_DENOMINATOR


def detector(c, y, site, v):
    """The bright filter is a subnormalized occupied-orbital effect, including doubles."""
    a, b, _ = balance.pairs(c.book, site, site+1)
    both = c.book.occupied[:, site:site+2].sum(axis=1) == 2
    hit = abs(y[:, a]*v[0].conjugate()+y[:, b]*v[1].conjugate())**2
    return hit.sum(axis=1)+np.vdot(v, v).real*(abs(y[:, both])**2).sum(axis=1)


def rates(f, *, shift=0., graded=True, other=None):
    c = Closed(f, f if other is None else other, phase=kinetic_plan.phase(), graded=graded)
    v = lane.probe(f)
    w = np.array([1., -1.])*lane.probe(f if other is None else other).conj()
    banks = []
    for k in (0, 1):
        x = prepare(c, False, bool(k))
        y = c.evolve(x, k, TIMES, shift)
        left = detector(c, y, 4, v)
        right = np.vdot(w, w).real-detector(c, y, 6, w)
        banks.append([left, right])
    if np.min(banks) < -1e-10 or np.max(banks) > 1+1e-10:
        raise ValueError("Invalid local rates")
    return np.clip(banks, 0., 1.)


def narrow(intervals, t, lo, hi):
    """Intersect with every admissible winding of one cosine observation."""
    if lo > 1 or hi < -1:
        raise ValueError("Impossible cosine")
    begin, end = acos(min(hi, 1.)), acos(max(lo, -1.))
    out = []
    for a, b in intervals:
        for j in range(int(a*t/(2*pi))-1, ceil(b*t/(2*pi))+2):
            for x, y in ((begin, end), (-end, -begin)):
                l = max(a, (x+2*j*pi)/t)
                r = min(b, (y+2*j*pi)/t)
                if l <= r:
                    out.append((l, r))
    if not out:
        raise ValueError("No compatible kinetic shift")
    merged = []
    for l, r in sorted(out):
        if merged and l <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(r, merged[-1][1])
        else:
            merged.append((l, r))
    return merged


def infer(excess, error, impulse):
    """Use a common lower bound on m for leakage and alias control, then test it."""
    if impulse[1] > .0007:
        raise ValueError("Uncalibrated weak scale")
    lo, hi = excess[0]-error, excess[0]+error
    if lo <= 0:
        raise ValueError("Missing excess")
    intervals = [(0., .0007**2/(2*LOW))]
    for t, observed in zip(TIMES[1:], excess[1:], strict=True):
        eps = error+2*(.0007/(2*LOW))**2
        intervals = narrow(intervals, t, 2*(observed-eps)/hi-1, 2*(observed+eps)/lo-1)
    if len(intervals) != 1:
        raise ValueError("Unresolved kinetic aliases")
    m = kinetic_plan.invert((0., 0.), intervals[0], impulse)
    if m[1] < LOW:
        raise ValueError("The required price bound fails")
    return dict(increment=intervals[0], price=m)


def sample(impulse, trials=16_000_000, seed=1129):
    rng = np.random.default_rng(seed)
    count = 4*len(FIELDS)*len(TIMES)
    eps = 2*sqrt(log(2*count/.01)/(2*trials))+1e-5
    rows = []
    for f in FIELDS:
        p = rates(f)
        k = rng.binomial(trials, p)
        for side in range(2):
            x = k[:, side]
            reading = infer((x[1]-x[0])/trials, eps, impulse)
            rows.append(dict(field=f, side=side, hits=x.tolist(), **reading))
    return dict(times=TIMES, trials=trials, seed=seed, count=count, error=eps, rows=rows)
