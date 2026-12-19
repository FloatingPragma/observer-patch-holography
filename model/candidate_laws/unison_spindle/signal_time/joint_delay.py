"""A simultaneous constraint on the four delay centroids in a settlement."""
import numpy as np
from scipy.stats import chi2

from . import certificate
from .waveform import LIMIT

BINS = 300


def marginal(t, reading, cov):
    # Residual first moment minus proposed centroid times gain.
    x, y = reading
    var = cov[1, 1]-2*t*cov[0, 1]+t*t*cov[0, 0]
    return y-t*x, var


def projected(cross, x, y):
    return cross[1, 1]-x*cross[0, 1]-y*cross[1, 0]+x*y*cross[0, 0]


def station(values, cov, cross, bins=BINS):
    """Lower bound by change bin. One witness per pair of centroid intervals."""
    cuts = np.linspace(-LIMIT, LIMIT, bins+1)
    mid = .5*(cuts[:-1]+cuts[1:])
    x, y = mid[:, None], mid[None, :]
    p, a = marginal(x, values[0], cov[0])
    q, b = marginal(y, values[1], cov[1])
    c = projected(cross, x, y)
    det = a*b-c*c
    # Any witness gives a valid bound. Near a singularity use zero.
    good = det > 1.e-10*a*b
    r = np.divide(b*p-c*q, det, out=np.zeros_like(det), where=good)
    s = np.divide(a*q-c*p, det, out=np.zeros_like(det), where=good)
    lower = np.full_like(det, np.inf)
    for u in (cuts[:-1, None], cuts[1:, None]):
        h, f = marginal(u, values[0], cov[0])
        for v in (cuts[None, :-1], cuts[None, 1:]):
            k, g = marginal(v, values[1], cov[1])
            z = projected(cross, u, v)
            terms = (2*r*h, 2*s*k, -r*r*f, -s*s*g, -2*r*s*z)
            guard = 1.e-8*(1.+sum(abs(t) for t in terms))
            lower = np.minimum(lower, sum(terms)-guard)
    if not np.isfinite(lower).all():
        raise ArithmeticError('unstable witness')
    # A bin difference j-i allows (j-i +/- 1) times the bin width.
    ids = np.arange(bins)
    out = np.full(2*bins-1, np.inf)
    np.minimum.at(out, ids[None, :]-ids[:, None]+bins-1, lower)
    return np.maximum(0., out)


def gap(near, far, delta):
    """Second difference. Work with integer endpoints for the sum constraint."""
    n = (len(near)+1)//2
    if len(near) != 2*n-1 or len(far) != len(near) or not isinstance(delta, int):
        raise ValueError('incompatible delay bins')
    a = np.arange(len(near))
    keep = np.abs((a[None, :]-a[:, None])*2*LIMIT-n*delta) <= 4*LIMIT
    if not keep.any():
        raise ValueError('outside the entire support')
    return float((near[:, None]+far[None, :])[keep].min())


def assess(series, marks):
    costs = {}
    for key, (_, groups) in series.items():
        terms = [station(x, v, cross) for x, v, _, _, _, _, cross in groups]
        costs[key] = [gap(*terms, d) for d in (marks[key], 0)]
    samples = {}
    for size in range(1, 9):
        keys = [k for k in costs if abs(marks[k]) >= size]
        if not keys:
            continue
        scores = np.sum([costs[k] for k in keys], axis=0)
        limit = float(chi2.isf(.0005/8, 4*len(keys)))
        samples[str(size)] = dict(count=len(keys), lower=scores.tolist(), limit=limit)
    limit = float(chi2.isf(.0005/len(costs), 4))
    check = certificate.verify(*series[certificate.KEY], limit)
    return dict(bins=BINS, limit=limit, cases=costs, samples=samples, certificate=check)
