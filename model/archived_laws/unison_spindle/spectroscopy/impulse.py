"""An electric estimate of the loop coupling with arbitrary magnetic history."""
from collections import defaultdict
from functools import lru_cache

import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.stats import norm

from ...unison_loom import facets, relativity as kg
from .. import field_transfer
from . import drive, spatial

LIMIT = norm.isf(.01/(2*6*3))
BINS = 4096


@lru_cache(maxsize=32)
def rotate(length, initial):
    """Whiten electric differences and diagonalize the accumulated loop response."""
    total = np.tri(length)
    # At a later start the first opening gives the initial field for the
    # whole interval. Its noise is shared among all cumulative differences.
    cov = np.eye(length)+float(initial)
    lower = np.linalg.cholesky(cov)
    whitening = np.linalg.inv(lower)
    u, s, vh = np.linalg.svd(whitening@total)
    return u.T@whitening, s, vh


def channels(opening, closing, loop, flux, alpha, initial):
    """Two independent unit-variance columns, E[Y] = g s E[X]."""
    left, gain, right = rotate(len(flux), initial)
    baseline = opening[0] if initial else 0.
    y = (left@(baseline+np.cumsum(flux, axis=0)-closing))*np.sqrt(kg.S)
    x = (right@loop)*np.sqrt(kg.S/alpha)
    return x, y, gain[:, None]*np.sqrt(alpha)


def coefficients(x, y, s, aim):
    """Degree-two numerator and degree-four conditional variance in g."""
    weight = s/(1+(aim*s)**2)**2
    numerator = np.array([np.sum(weight*z) for z in (x*y, s*(y*y-x*x), -s*s*x*y)])
    variance = np.array([np.sum(weight**2*z) for z in (
        x*x, 2*s*x*y, s**2*(x*x+y*y), 2*s**3*x*y, s**4*y*y)])
    return numerator, variance


def score(numerator, variance, gain):
    if poly.polyval(gain, variance) <= 0.:
        raise ArithmeticError('degenerate electric projection')
    return float(poly.polyval(gain, numerator)/np.sqrt(poly.polyval(gain, variance)))


def interval(numerator, variance):
    """Conservative closed-bin cover on the sampled branch 0 <= g <= 2."""
    z = poly.polymul(numerator, numerator)
    diff = poly.polysub(z, LIMIT**2*variance)
    if not np.all(np.isfinite(diff)):
        raise ArithmeticError('nonfinite comparison')
    r = 1/BINS
    middle = r*(2*np.arange(BINS)+1)
    first = poly.polyder(diff)
    curvature = poly.polyval(2., abs(poly.polyder(first)))
    pad = r*abs(poly.polyval(middle, first))+.5*r*r*curvature
    scale = poly.polyval(2., abs(diff))
    keep = poly.polyval(middle, diff) <= pad+1.e-10*max(1., scale)
    edges = np.flatnonzero(np.diff(np.r_[False, keep, False])).reshape(-1, 2)
    return (2*r*edges).tolist()


def readings(info, tape):
    """Use transfers and the actual meters. There is no replay of the drive."""
    inst = kg.instrument(info)
    raw = field_transfer.projected(tape, inst)
    opening, loop, closing = raw.reshape(-1, 3, 24).transpose(1, 0, 2)
    mesh = kg.layout(info)
    j = drive.current(info, mesh)@inst['P']
    if len(j) != len(opening):
        raise ValueError('incomplete electric readings')
    return dict(opening=opening, closing=closing, loop=loop, flux=j), inst


def group(records):
    accum = defaultdict(list)
    cases = {}
    ranges = {}
    proposed = kg.H*spatial.proposal(2, spatial.chart())['finite']
    for key, info, tape in records:
        if key in cases or info['level'] != 2:
            raise ValueError('different or repeated sphere')
        meters, inst = readings(info, tape)
        cases[key] = info['passes']
        for period, where in [('all', slice(None)), ('first', slice(kg.WINDOW)),
                              ('later', slice(kg.WINDOW, None))]:
            block = {k:v[where] for k, v in meters.items()}
            if not len(block['loop']):
                continue
            x, y, s = channels(**block, alpha=inst['alpha'], initial=period == 'later')
            # First three degrees have diagonal noise by the instrument check.
            scale = coefficients(x[:, :15], y[:, :15], s[:, :15]*proposed[:15], 1.)
            accum[period, 'scale'].append(scale)
            for n, b in enumerate(facets.sectors()):
                # Separate sectors because the fourth and second can share noise.
                native = inst['k'][b]*kg.H
                if np.max(abs(native-ranges.setdefault(n, native[0]))) > 1.e-10:
                    raise ValueError('sector splits')
                coeff = coefficients(x[:, b], y[:, b], s[:, b], proposed[b])
                accum[period, n].append(coeff)
    rows = {}
    for period in ('all', 'first', 'later'):
        rows[period] = []
        for n, b in enumerate(facets.sectors()):
            inputs = accum[period, n]
            if not inputs:
                raise ValueError('no observations in this window')
            num, var = map(sum, zip(*inputs, strict=True))
            rows[period].append(dict(kh=float(ranges[n]), intervals=interval(num, var),
                native=score(num, var, ranges[n]), proposal=score(num, var, proposed[b.start]),
                zero=score(num, var, 0.)))
    shared = {}
    for period in rows:
        num, var = map(sum, zip(*accum[period, 'scale'], strict=True))
        shared[period] = dict(intervals=interval(num, var), at_one=score(num, var, 1.))
    return dict(reports=sum(cases.values()), later=sum(max(0, t-kg.WINDOW) for t in cases.values()),
                limit=float(LIMIT), tests=rows, scale=shared)
