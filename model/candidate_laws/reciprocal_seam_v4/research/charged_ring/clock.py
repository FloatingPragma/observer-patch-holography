"""Calibrate a single addition against two static readings and a neutral comparison."""

from math import asin, ceil, floor, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from .release import EYE, wave

PHASES = np.array([1., -1., 1j, -1j])
DELAYS = (1, 4, 16, 64, 256, 1024)


def interfere(u, x, y):
    """Retain missed arrivals as well as each successful projection."""
    out = u @ ((x+y)/sqrt(2))
    ports = (x + PHASES[:, None]*y)/sqrt(2)
    return abs(ports.conj() @ out)**2


def banks(s, seat, store, t):
    """One stationary charged transfer, two separate idle transfers and a neutral dimer."""
    neutral = Sector([(0, 1)], {0: 4, 1: 0}, [0])
    even = np.array([1., 1.])/sqrt(2)
    odd = np.array([1., -1.])/sqrt(2)
    park = EYE[store]
    idle = expm(-1j*t*s.idle)
    return np.array([interfere(expm(-2j*t*s.h), wave(seat), park),
                     interfere(idle, EYE[0], park),
                     interfere(idle, EYE[1], park),
                     interfere(expm(-2j*t*neutral.hamiltonian), odd, even)])


def read(tables, allowance):
    """Unwrap only a unique intersection with the shorter delays."""
    if not tables or not 0 < 2*sqrt(2)*allowance < 1:
        raise ValueError("Unresolved clock")
    spread = 4*asin(2*sqrt(2)*allowance)
    lo, hi = -pi/2, pi/2
    for t, table in sorted(tables.items()):
        p = np.asarray(table, dtype=float)
        if (not isinstance(t, int) or t < 1 or p.shape != (4, 4)
                or not np.all((0 <= p) & (p <= 1))):
            raise ValueError("Invalid clock readings")
        if np.max(abs(p[:, ::2]+p[:, 1::2]-1)) > 2*allowance:
            raise ValueError("Lost probability in the comparison")
        v = p @ PHASES
        if np.max(abs(abs(v)-1)) > 2*sqrt(2)*allowance:
            raise ValueError("Lost clock visibility")
        phase = np.angle(v[0]*np.prod(v[1:].conj()))
        first = ceil((2*t*lo-phase-spread)/(2*pi))
        last = floor((2*t*hi-phase+spread)/(2*pi))
        if first != last:
            raise ValueError("Missing or ambiguous phase continuation")
        centre = phase+2*pi*first
        lo, hi = max(lo, (centre-spread)/(2*t)), min(hi, (centre+spread)/(2*t))
    return float(lo), float(hi)


def measure(s, trials=100_000, seed=311, risk=.01):
    """One simultaneous interval family over both seats, stores, signs and delays."""
    if (not isinstance(trials, int) or trials < 1 or not 0 < risk < 1):
        raise ValueError("Supply the trial count and risk")
    rng = np.random.default_rng(seed)
    guard = 1e-10
    error = sqrt(log(2*4*16*len(DELAYS)/risk)/(2*trials)) + guard
    records = []
    for store in (12, 13):
        for seat in (0, 1):
            values = {t: banks(s, seat, store, t) for t in DELAYS}
            hits = {t: rng.binomial(trials, v) for t, v in values.items()}
            rates = {t: h/trials for t, h in hits.items()}
            records.append(dict(store=store, seat=seat, inferred=read(values, guard),
                                sampled=read(rates, error),
                                hits={t: h.tolist() for t, h in hits.items()}))
    return dict(seed=seed, trials=trials, risk=risk, readings=records)
