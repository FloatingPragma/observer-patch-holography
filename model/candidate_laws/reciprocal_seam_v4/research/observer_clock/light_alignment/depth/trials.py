"""Synthetic finite-count check with independent copies at every appointment."""

import json
from math import sqrt

import numpy as np
from scipy.stats import beta, norm

from . import contact, readout as q
from .....openwave.joint_field.vacuum import CHI, J

SEED = 12071197
PAIRS = 2**36
SHOTS = 2**34
RISK = .01/24


def ratio_interval(value, width):
    """Last axis before the interval is (u,v), both strictly positive."""
    lo, hi = value-width, value+width
    if np.min(lo) <= 0:
        raise ValueError("Nonpositive endpoint")
    return np.stack((lo[..., 1]/hi[..., 0], hi[..., 1]/lo[..., 0]), axis=-1)


def sampled_returns(rng, readings, variance):
    weights = q.filters()
    allocation = abs(weights).max(axis=(0, 1))
    counts = np.maximum(1, np.ceil(PAIRS*allocation/allocation.sum())).astype(np.int64)
    # Sufficient statistics of independent on/off differences at each stop.
    scale = np.sqrt((2*variance/J**2)/counts[:, None])
    means = rng.normal(readings, scale)
    variance_cap = sqrt(2)/(4*CHI)
    stderr = np.sqrt((weights**2/counts).sum(axis=-1)*2*variance_cap/J**2)
    width = norm.isf(RISK/2)*stderr + q.errors()[:, None]
    return int(counts.sum()), ratio_interval(q.forecast(means), width)


def sampled_fringes(rng, amplitude):
    probes = np.stack((amplitude.real, amplitude.imag), axis=-1)
    hits = rng.binomial(SHOTS, (1+probes)/2)
    if (hits == 0).any() or (hits == SHOTS).any():
        raise ValueError("Endpoint requires a one-sided interval")
    lo = 2*beta.ppf(RISK/2, hits, SHOTS-hits+1)-1
    hi = 2*beta.isf(RISK/2, hits+1, SHOTS-hits)-1
    inner = np.linalg.norm(np.maximum(0, np.maximum(lo, -hi)), axis=-1)
    outer = np.linalg.norm(np.maximum(abs(lo), abs(hi)), axis=-1)
    if np.min(inner) <= 0 or np.max(outer) >= 1:
        raise ValueError("Visibility not resolved inside the unit disc")
    lower = np.log(outer[:, 1])/(4*np.log(inner[:, 0]))
    upper = np.log(inner[:, 1])/(4*np.log(outer[:, 0]))
    return hits, np.stack((lower, upper), axis=-1)


def simulate(returns, modes, phase, mean):
    rng = np.random.default_rng(SEED)
    count, forecast = sampled_returns(rng, returns, (modes[:, 0]**2).sum(axis=-1))
    hits, held = sampled_fringes(rng, contact.observed(modes[:, 0], phase, mean))
    return dict(seed=SEED, pairs_per_receiver=count, per_quadrature=SHOTS,
                hits=hits.tolist(), projected=forecast.tolist(), charge=held.tolist())


if __name__ == "__main__":
    chart, d, readers, returns = q.experiment()
    modes, phase = q.instrument(chart, readers)
    _, _, mean = contact.deposits(chart, readers, d)
    print(json.dumps(simulate(returns, modes, phase, mean), indent=2, allow_nan=False))
