"""Separate activation, delay and opposed-mode clocks on one twelve-port bank."""

from math import log, sin, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

from ..open_guide import return_clock as clock
from . import predict

# Union bound for both sides including all source settings, all three position banks,
# all 12 by 12 angular orders, the sign comparisons, calibrations and controls below.
BINS = 8192
TRIALS = predict.TRIALS
ERROR = sqrt(log(2*BINS/.01)/(2*TRIALS))+1e-8


def delay(held, z, v, rng):
    # The near contact holds exactly one stock. Compare it with the parked arm.
    energies, u = np.linalg.eigh(held[:24, :24])
    weights = np.linalg.norm(u.conj().T @ np.kron(z, v[:, None]), axis=1)**2
    t = np.add.outer(clock.OFFSETS, np.arange(145))
    overlap = np.exp(-1j*t[..., None]*energies) @ weights
    p = .5+.5*(overlap[..., None]*clock.SETTINGS).real
    rates = np.einsum("ijk,j->ik", p, binom.pmf(np.arange(145), 144, .5))
    k = rng.binomial(TRIALS, rates)
    return dict(counts=k.tolist(), price=clock.line(k, TRIALS, ERROR+1e-7))


def activation(a, v, z, cal, rng):
    # Average one signed matched exchange over the five decomposed port matchings.
    u = np.kron(z, v[:, None])
    y = (u[:12].conj()*(a @ u[12:])).sum().real/5
    k = rng.binomial(TRIALS, [.5-y, np.linalg.norm(u[12:])**2])
    estimated = []
    for sign, g, unit in zip((-1, 1), cal["gain"], cal["unit"], strict=True):
        x, t = np.clip(k/TRIALS+sign*ERROR, 0, 1)
        estimated.append(2*g*x+9*unit*t)
    return dict(counts=k.tolist(), work=estimated)


def between(rates, gain, rng):
    """Infer m from B. Use only a neutral calibration and three occupation differences."""
    hits = rng.binomial(TRIALS, rates)
    a, b, d = 2*(hits[:, 1]-hits[:, 0])/TRIALS
    c = d-(a+b)/2
    p = np.linalg.eigvalsh([[a, c], [c, b]])[-1]
    g = sum(gain)/2
    k = sqrt(2)*g
    # Compare probabilities at the midpoint gain by the one-count unitary bound.
    r = 12*ERROR+sqrt(2)*(gain[1]-gain[0])

    def fall(x):
        e = sqrt(x*x+k*k)
        return .5*(k*sin(e)/e)**2

    if p+r >= fall(0) or p-r <= fall(2):
        raise ValueError("Unresolved kinetic price")
    estimates = [brentq(lambda x: fall(x)-y, 0, 2) for y in (p+r, p-r)]
    return dict(counts=hits.tolist(), maximum=(p-r, p+r), price=estimates)
