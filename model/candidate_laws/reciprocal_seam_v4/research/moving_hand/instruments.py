"""Exposures and sampling bounds fixed for both receivers."""

from math import log, sqrt

import numpy as np

N = 1024
PASSES = 4
WAVES = ((0, 65536), (2, 1024), (5, 1024), (8, 1024))
STOPS = (8192, 16384)
TRIALS = 2**38
MAX_CELLS = 1024
PENALTY = log(2*MAX_CELLS/.01)/TRIALS


def interval(k):
    """Invert the two Bernstein tails with variance bounded by the mean."""
    if type(k) is not int or not 0 <= k <= TRIALS:
        raise ValueError("Invalid binary total")
    p = k/TRIALS
    t = PENALTY
    # |p-m| <= sqrt(2tm)+2t/3 implies |p-m| <= sqrt(2tp)+4t.
    d = sqrt(2*t*p)+4*t+1e-13
    return max(0., p-d), min(1., p+d)


def binomial(rng, probability):
    if not -1e-13 <= probability <= 1+1e-13:
        raise ValueError("Invalid probability")
    return int(rng.binomial(TRIALS, min(1., max(0., probability))))


def multinomial(rng, probabilities):
    """Include the complementary output in the last bin."""
    p = np.array(probabilities)
    if not np.all(np.isfinite(p)) or np.min(p) < 0 or np.sum(p) > 1+1e-12:
        raise ValueError("Incomplete outcome law")
    return rng.multinomial(TRIALS, [*p, max(0., 1-sum(p))]).tolist()
