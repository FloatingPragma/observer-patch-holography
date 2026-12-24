"""Lower bounds on the number of openings that need motion within one turn."""

import numpy as np

from .. import clock
from . import bounds, local, panel, response

LIMIT = float(np.log(1/.0005))
SLOW = 1/16


def stopped(model, tied):
    """Enclose |x| <= SLOW, with either a fixed ratio or a free doublet."""
    edges, step = np.linspace(-SLOW, SLOW, 33, retstep=True)
    lo, hi = np.ones(len(model.z)), np.zeros(len(model.z))
    if tied:
        # The second derivative of the probability is bounded by rho squared.
        for x in edges:
            p = model.probability(x, clock.RHO*x)
            lo = np.minimum(lo, p)
            hi = np.maximum(hi, p)
        pad = (step*clock.RHO)**2/8
        return lo-pad, hi+pad
    # In the triplet subtract half the identity. Both endpoint vectors
    # have norm 1/sqrt(2), so |T| has speed at most 1/4.
    c = abs(model.high)
    for x in edges[:-1]+step/2:
        t = abs(model.triplet(x))
        lo = np.minimum(lo, np.maximum(0., abs(t-c)-step/8)**2)
        hi = np.maximum(hi, (t+c+step/8)**2)
    return lo, hi


def omit(total, positive):
    """How many groups would have to violate the union of the two nulls?"""
    if total <= LIMIT:
        return 0
    removed = np.cumsum(np.sort(positive)[::-1])
    return int(1+np.searchsorted(removed, total-LIMIT))


def lower(log_gain, start, booking):
    total = float(log_gain.sum())
    positive = np.maximum(log_gain, 0.)
    return dict(log_evidence=total, signs=omit(total, positive),
                sources=omit(total, np.bincount(start, weights=positive)),
                settlements=omit(total, np.bincount(booking, weights=positive)))


def measure(data, booking):
    model = response.Response(data)
    p = model.probability(*bounds.calibration()['spindle'])
    left, right = local.fast_band(model, 2*np.pi)
    results = dict(cutoff=LIMIT, slow=SLOW)
    for name in ('ratio', 'free'):
        lo, hi = stopped(model, name == 'ratio')
        union = np.minimum(left, lo), np.maximum(right, hi)
        q = local.clipped(p, union)
        mask = p != q
        a, b = p[mask, None], q[mask, None]
        logs = np.where(data['answer'][mask], np.log(a/b), np.log((1-a)/(1-b)))
        if not np.all(np.isfinite(logs)):
            raise ArithmeticError('singular window test')
        summary = local.score(p, union, data['answer'])
        np.testing.assert_allclose(logs.sum(axis=0), summary['log_evidence'], atol=1.e-9, rtol=0.)
        results[name] = dict(informative=int(mask.sum()), **{
            arm: lower(logs[:, j], data['start'][mask], booking[mask])
            for j, arm in enumerate(panel.ARMS)})
    return results
