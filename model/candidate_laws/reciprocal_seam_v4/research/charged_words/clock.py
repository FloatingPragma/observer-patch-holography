"""Frequencies from terminal arrivals on two isolated native v4 contacts."""

from math import asin, ceil, floor, pi, sqrt

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import Sector
from ..contact_order.speed import STOPS
from ..contact_order.work import interval


def edge(stock=5, background=0):
    return Sector([(0, 1)], {0: stock, 1: 0}, [CHARGE_THIRDS[stock]+background])


def arrivals(s):
    return np.array([s.distribution(n)[s.initial[::-1]] for n in STOPS])


def period(p):
    """Enumerate all aliases of A sin²(n w) on the first half turn."""
    if np.shape(p) != (len(STOPS), 2) or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Require one binary interval at each stop")
    (lo, hi), (a, b) = p[:2]
    if lo <= 0 or 4*lo <= b or np.any(p[:, 0] > p[:, 1]):
        raise ValueError("The first two arrivals do not resolve the contrast")
    strength = 4*lo**2/(4*hi-a), min(1., 4*hi**2/(4*lo-b))
    windows = [(0., pi/2)]
    for n, (l, r) in zip(STOPS, p, strict=True):
        if l > strength[1]:
            raise ValueError("A later return exceeds the inferred contrast")
        low = asin(sqrt(l/strength[1]))
        high = asin(sqrt(min(1., r/strength[0])))
        parts = []
        for u, v in windows:
            for x, y in ((low, high), (-high, -low)):
                for j in range(ceil((n*u-y)/pi), floor((n*v-x)/pi)+1):
                    parts.append((max(u, (x+j*pi)/n), min(v, (y+j*pi)/n)))
        windows = []
        for u, v in sorted(parts):
            if u > v:
                continue
            if windows and windows[-1][1] >= u:
                windows[-1] = windows[-1][0], max(windows[-1][1], v)
            else:
                windows.append((u, v))
    if len(windows) != 1:
        raise ValueError("An alias survives or the reports are inconsistent")
    return windows[0]


def read(bounds):
    slow, fast = map(period, np.asarray(bounds))
    return dict(neutral=slow, charged=fast, difference=(fast[0]-slow[1], fast[1]-slow[0]))


def sample(stock=5, trials=2_000_000, seed=541, risk=.01, *, background=0):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    p = np.array([arrivals(edge(4)), arrivals(edge(stock, background))])
    guard = 1e-10
    if np.max(p) > 1+guard:
        raise ValueError("Invalid terminal probabilities")
    p = np.clip(p, 0., 1.)
    ideal = read(np.clip(np.stack((p-guard, p+guard), axis=-1), 0., 1.))
    hits = np.random.default_rng(seed).binomial(trials, p)
    bounds = [[interval(k, trials, risk/p.size) for k in row] for row in hits]
    return dict(stock=stock, background=background, stops=STOPS, trials=trials, seed=seed, risk=risk,
                hits=hits.tolist(), rates=p.tolist(), ideal=ideal, sampled=read(bounds))


def residual(runs):
    """Interpolate the squared frequency against squared distance from charge balance."""
    g = max(x["neutral"][0] for x in runs), min(x["neutral"][1] for x in runs)
    if g[0] <= 0 or g[0] > g[1]:
        raise ValueError("The neutral clocks disagree")
    (a, b), (x, y) = [v["charged"] for v in runs]
    zero = (9*x*x-b*b)/8, (9*y*y-a*a)/8
    predicted = 3*a*a-2*y*y, 3*b*b-2*x*x
    if min(*zero, *predicted) <= 0:
        raise ValueError("No resolved frequency at a control setting")
    return dict(ordinary=(a-g[1], b-g[0]), near=(x-g[1], y-g[0]),
                intercept=(sqrt(zero[0])-g[1], sqrt(zero[1])-g[0]),
                held_out=(sqrt(predicted[0])-g[1], sqrt(predicted[1])-g[0]))


def controls(trials=2_000_000, seed=569, risk=.01):
    if not 0 < risk < 1:
        raise ValueError("Invalid risk")
    exposed = [sample(5, trials, seed+i, risk/3, background=i) for i in (0, 1)]
    estimate = residual([row["sampled"] for row in exposed])
    third = sample(5, trials, seed+2, risk/3, background=-1)
    return dict(inputs=exposed, prediction=estimate, check=third)
