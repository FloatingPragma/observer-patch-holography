"""Count arrivals directly on holder 4, with a second method for the clock gap."""

from math import asin, pi, sqrt

import numpy as np
from scipy.stats import beta

from . import bulk
from .independent import filter_tracks, histogram, launch, parallel, path
from .separation import certificate, receipt
from .source import competition, source_receipt


def probe(pitch):
    """Four occupied spectators outside 2 through 5. One signal in 3 and 5."""
    u = np.eye(10, dtype=complex)
    if pitch is not None:
        z = np.exp(1j*pitch)
        u[np.ix_([3, 5], [3, 5])] = np.array([[1, 1], [-z, z]])/sqrt(2)
    return u[:, [2, 0, 4, 1, 3, 5, 6, 7, 8, 9]]


SETTINGS = (None, 0, pi/2, -pi/2, pi)


def readings(s):
    """At most one arrival is possible in the cone, even with labelled tracks."""
    return np.array([abs(s.evolve(1 if k is None else 2, probe(k)[:, 5])[4])**2
                     for k in SETTINGS])


def direct(bounds):
    """p measures one transfer. Fit the signed imbalance before looking at pi."""
    (p, q), (x, y), (a, b), (c, d) = bounds
    for lo, hi in bounds:
        bulk.interval(lo, hi)
    low, high = (a-d)/2, (b-c)/2
    if low <= 0 <= high:
        raise ValueError("Unresolved direction")
    peak = min(q, max(p, .5))
    if a+c > 2*peak*(1-peak) or b+d < 2*min(p*(1-p), q*(1-q)):
        raise ValueError("Incompatible moving banks")
    weak, strong = sorted([abs(low), abs(high)])
    rest = bulk.interval(weak**2/y, strong**2/x)
    if x+rest[0] > b+d or y+rest[1] < a+c:
        raise ValueError("Loss of two-path visibility")
    z = bulk.interval(rest[0]/(2*q), rest[1]/(2*p))
    return dict(direction=1 if low > 0 else -1, rest=rest,
                pair=tuple(2*asin(sqrt(i)) for i in z))


def sample(rates, seed=311, trials=2**23, risk=.01):
    """Five simultaneous two-sided binomial intervals, including the withheld bank."""
    if not 0 < risk < 1 or trials < 1 or np.shape(rates) != (5,):
        raise ValueError("Supply the five probabilities, trial count and risk")
    hits = np.random.default_rng(seed).binomial(trials, rates)
    tail = risk/10
    bounds = []
    for h in hits.tolist():
        lo = beta.ppf(tail, h, trials-h+1) if h else 0
        hi = beta.isf(tail, h+1, trials-h) if h < trials else 1
        bounds.append((max(0., lo-1e-10), min(1., hi+1e-10)))
    return dict(seed=seed, trials=trials, risk=risk, hits=hits.tolist(),
                prediction=direct(bounds[:4]), observed=bounds[4])


def bunch(first):
    accepted, _ = filter_tracks(first)
    s = path(first)
    u = np.stack([s.evolve(2, e) for e in np.eye(10)]).T
    sharp = np.zeros_like(accepted)
    sharp[tuple(range(5))] = 1
    return {name: histogram(parallel(u, launch(v)), 4).tolist()
            for name, v in (("filtered", accepted), ("labelled", sharp))}


def experiment():
    prices = list(competition())
    best = {}
    for key in prices[0][1]:
        least = min(row[key] for _, row in prices)
        best[key] = dict(minimum=least, ties=sum(row[key] == least for _, row in prices))
    cases = []
    for first in (0, 1):
        p = readings(path(first))
        cases.append(dict(first=first, source=source_receipt(10, first),
                          preparation=receipt(first), arrival=bunch(first),
                          bulk=bulk.report(first), direct=p.tolist(), counts=sample(p)))
    return dict(patterns=len(prices), competition=best, contraction=str(certificate()),
                lost_exchange=receipt(1, gain=0), cases=cases)


if __name__ == "__main__":
    import json
    print(json.dumps(experiment(), indent=2, allow_nan=False))
