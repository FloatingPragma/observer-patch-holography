"""Necessary and sufficient bounds on the prefix for each hidden bit."""
from itertools import combinations

import numpy as np
from scipy.special import ndtr
from scipy.stats import chi2

from ..registration.prefix import WORDS

RISKS = (.01, .1)


def distances(means, meter, *, centred=False):
    """Cumulative squared distances and losses, in units of the error variance."""
    if means.shape != (4,)+meter.shape or meter.ndim != 3 or not meter.size:
        raise ValueError('incomplete meter block')

    def squared(x):
        if centred:
            # Sequential orthogonal contrasts discard just the constant per column.
            t = np.arange(1, len(x)+1)[:, None, None]
            x = np.diff(np.cumsum(x, axis=0)/t, axis=0)*np.sqrt(t[1:]*t[:-1])
            x = np.concatenate((np.zeros((1, *x.shape[1:])), x))
        return np.cumsum(np.sum(x*x, axis=(1, 2)))/3.

    d = np.zeros((len(meter), 4, 4))
    for a, b in combinations(range(4), 2):
        d[:, a, b] = d[:, b, a] = squared(means[a]-means[b])
    return d, np.stack([squared(x-meter) for x in means], axis=1)


def partition(bit):
    if bit not in (0, 1):
        raise ValueError('unknown send')
    return np.argsort(WORDS[:, bit], kind='stable')


def pair_bounds(squared, bit):
    """Binary lower bound for any reader and a union bound for nearest word."""
    ids = partition(bit)
    d = squared[:, ids][:, :, ids]
    tails = ndtr(-.5*np.sqrt(d[:, :2, 2:]))
    lower = tails.max(axis=(1, 2))
    # Coincident competitors give the very same comparison.
    first = tails.sum(axis=2).max(axis=1)/np.where(d[:, 2, 3] == 0., 2., 1.)
    second = tails.sum(axis=1).max(axis=1)/np.where(d[:, 0, 1] == 0., 2., 1.)
    tied = (d[:, :2, 2:] == 0.).any(axis=(1, 2))
    return lower, np.where(tied, 1., np.maximum(first, second))


def linear(squared, bit):
    """Find a separating direction and certify it on each of the four means."""
    # A point on the second segment minus a point on the first is w0 + r u + s v.
    ids = partition(bit)
    a, b, c = np.array([[-1., 0., 1., 0.], [1., -1., 0., 0.], [0., 0., -1., 1.]])[
        :, np.argsort(ids)]
    gram = -.5*squared

    def dot(u, v):
        return u@gram@v

    bb, cc, bc, ab, ac = dot(b, b), dot(c, c), dot(b, c), dot(a, b), dot(a, c)
    det = bb*cc-bc**2
    # The stationary point and minima on all four sides. Score every candidate
    # by its actual projected margin even when the segments are nearly parallel.
    def unit(num, den):
        return np.clip(np.divide(num, den, out=np.zeros_like(num), where=den > 0.), 0., 1.)

    candidates = [(unit(bc*ac-cc*ab, det), unit(bc*ab-bb*ac, det))]
    for fixed in (np.zeros(len(squared)), np.ones(len(squared))):
        candidates.extend([(fixed, unit(-ac-fixed*bc, cc)), (unit(-ab-fixed*bc, bb), fixed)])
    r, s = (np.stack(col, axis=1) for col in zip(*candidates, strict=True))
    w = a+r[:, :, None]*b+s[:, :, None]*c
    coords = np.einsum('tij,tkj->tki', gram, w)
    norm2 = (w*coords).sum(axis=-1)
    left = coords[:, :, ids[:2]].max(axis=-1)
    right = coords[:, :, ids[2:]].min(axis=-1)
    good = norm2 > 1.e-10*np.maximum(1., squared.max(axis=(1, 2))[:, None])
    width = np.where(good, (right-left)/np.sqrt(np.where(good, norm2, 1.)), -np.inf)
    best = np.arange(len(width)), width.argmax(axis=1)
    return ndtr(-.5*width[best]), w[best], .5*(left+right)[best]


def time(squared, losses, bit):
    """At each risk choose a fixed prefix using the controls alone. Then read it."""
    if (squared.shape != (len(losses), 4, 4) or losses.shape != (len(losses), 4)
            or not len(losses) or not np.isfinite(losses).all()
            or not np.isfinite(squared).all() or np.any(squared < 0.)):
        raise ValueError('invalid prefix statistics')
    low, nearest = pair_bounds(squared, bit)
    line, w, midpoint = linear(squared, bit)
    upper = np.minimum(nearest, line)
    if np.any(upper < low-1.e-9) or not np.isfinite(upper).all():
        raise ArithmeticError('inconsistent risk bounds')

    def decide(t):
        if nearest[t] <= line[t]:
            return int(WORDS[np.argmin(losses[t]), bit]), 'word'
        return int(-.5*(losses[t]@w[t]) > midpoint[t]), 'line'

    result = {}
    for risk in RISKS:
        possible = np.flatnonzero(low <= risk+1.e-8)
        sufficient = np.flatnonzero(upper < risk-1.e-8)
        start = int(possible[0])+1 if len(possible) else len(low)+1
        if not len(sufficient):
            result[str(risk)] = [start, None, None, None]
            continue
        t = int(sufficient[0])
        value, rule = decide(t)
        result[str(risk)] = [start, t+1, value, rule]
    answer, rule = decide(-1)
    return dict(times=result, final=[answer, rule, float(upper[-1])])


def residual(loss, size):
    return float(min(1., 2*min(chi2.cdf(loss, size), chi2.sf(loss, size))))
