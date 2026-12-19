"""Distinguish a first resolved cut from the first possible response."""

from math import fsum, sqrt

import numpy as np
from scipy.special import ndtr, ndtri

from . import forecast

DISTANCES = (1, 2, 3, 4)
ONE_TAIL = .01/(2*len(forecast.CHANNELS)*len(DISTANCES)*forecast.LAGS)
CUTOFF = float(-ndtri(ONE_TAIL))
NOISE = sqrt(6)


def measure(channel, trial, full, observed):
    """Sufficient sums for projection along the first-report forecast."""
    n = len(observed)
    x = trial.reports[channel][1, :n]-trial.reports[channel][0, :n]
    y = full[channel][1, :n]-full[channel][0, :n]
    result = {}
    for d in DISTANCES:
        keep = trial.distance[channel] == d
        if not keep.any():
            continue
        for t in range(d-1, n):
            a, b = x[t, keep].ravel(), y[t, keep].ravel()
            z = observed[t, keep].ravel()
            result[channel, d, t+1] = (len(a), a@a, a@z, a@b, b@b)
    return result


def estimate(rows):
    if not rows:
        return None
    size, design, reading, target, signal = map(fsum, zip(*rows, strict=True))
    power = float(ndtr(sqrt(signal)/NOISE-CUTOFF))
    result = dict(starts=len(rows), readings=int(size), best_power=power)
    if design == 0:
        return result
    radius = CUTOFF*NOISE
    centre = reading/sqrt(design)
    return dict(**result, forecast=sqrt(design), projected=centre,
                lower=centre-radius, upper=centre+radius, disclosed=target/sqrt(design))


def summarize(rows):
    results = {}
    for channel in forecast.CHANNELS:
        for d in DISTANCES:
            cuts = {}
            for cut in range(d, forecast.LAGS+1):
                key = (channel, d, cut)
                cuts[str(cut)] = estimate([r[key] for r in rows if key in r])
            results[f'{channel}_{d}'] = cuts
    return dict(tail=ONE_TAIL, cutoff=CUTOFF, intervals=results)
