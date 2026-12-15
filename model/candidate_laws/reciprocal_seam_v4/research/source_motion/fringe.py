"""One charged launch. Only the A observers compare two interfering momentum ports."""

from math import asin, atan2, ceil, floor, log, pi, sqrt

import numpy as np

from . import guide, motion

SPACING = 3
STARTS = (0, *(8**j for j in range(8)))
STOPS = tuple(sorted({t+i*SPACING for t in STARTS for i in range(3)}))


def detector(f, mode, **settings):
    orbital, _ = guide.prepare(f)
    base = guide.beam(0, orbital)
    test = guide.beam(mode, orbital)
    start = guide.initial((base+test)/sqrt(2))
    ports = np.stack([(base+s*test)/sqrt(2) for s in (1, -1, 1j, -1j)])
    probes = np.column_stack((ports, np.zeros_like(ports)))
    e, v = np.linalg.eigh(guide.release(f, **settings))
    rates = []
    for t in STOPS:
        y = probes.conj() @ ((v*np.exp(-1j*t*e)) @ (v.conj().T @ start))
        rates.append(np.sum(abs(y)**2, axis=1))
    if np.min(rates) < -1e-10 or np.max(rates) > 1+1e-10:
        raise ValueError("Invalid one-charge detector rate")
    return np.clip(rates, 0., 1.)


def resolve(hits, trials, error):
    """Use only the four A outcomes. Resolve the phase of a two-line determinant."""
    z = {}
    for t, (a, b, c, d) in zip(STOPS, hits, strict=True):
        z[t] = complex(a-b, c-d)/trials
    radius = 2*sqrt(2)*error
    uncertainty = 4*radius+2*radius**2
    phases = []
    lo, hi = -pi/2, pi/2
    for t in STARTS:
        w = z[t]*z[t+2*SPACING]-z[t+SPACING]**2
        if abs(w) <= uncertainty:
            raise ValueError("The charged comparison cannot separate two lines")
        angle = atan2(w.imag, w.real)
        delta = asin(uncertainty/abs(w))
        if not t:
            origin = angle
            allowance = delta
            magnitude = abs(w)
            continue
        if abs(abs(w)-magnitude) > 2*uncertainty:
            raise ValueError("The two-line weight changed")
        angle -= origin
        delta += allowance
        first = ceil((2*t*lo-angle-delta)/(2*pi))
        last = floor((2*t*hi-angle+delta)/(2*pi))
        if first != last:
            raise ValueError("Inconsistent or ambiguous two-line phase")
        centre = angle+first*2*pi
        lo = max(lo, (centre-delta)/(2*t))
        hi = min(hi, (centre+delta)/(2*t))
        if lo > hi:
            raise ValueError("Inconsistent determinant")
        phases.append(dict(start=t, magnitude=abs(w), winding=first))
    return dict(interval=(lo, hi), phases=phases)


def sample(trials=8_000_000, seed=991, **settings):
    rng = np.random.default_rng(seed)
    rates = len(motion.FIELDS)*len(motion.MODES)*4*len(STOPS)
    error = sqrt(log(2*rates/.01)/(2*trials))+1e-7
    rows = []
    for f in motion.FIELDS:
        for j in motion.MODES:
            p = detector(f, j, **settings)
            k = rng.binomial(trials, p)
            fit = resolve(k, trials, error)
            rows.append(dict(field=f, mode=j, hits=k.tolist(), **fit))
    return dict(seed=seed, trials=trials, error=error, rates=rates, stops=STOPS, rows=rows)
