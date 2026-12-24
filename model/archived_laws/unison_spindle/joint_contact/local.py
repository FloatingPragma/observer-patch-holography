"""Bounds when the angles can be different at every single reading."""

import numpy as np
from scipy.special import logit

from . import bounds, response


def triangle(a, b, c):
    sizes = np.column_stack((abs(a), abs(b), abs(c)))
    total = sizes.sum(axis=1)
    return np.maximum(0., 2*sizes.max(axis=1)-total), total


def fast_band(model, rate, pieces=32):
    """Cover both directions of arbitrarily many turns. Permit unrelated phases."""
    if rate <= 0 or pieces < 1:
        raise ValueError('positive rate and partition required')
    z = model.z*model.coupled
    outside = abs(z) >= 5*rate
    z = np.where(outside, 0., z)
    # The sign of x-.2z is fixed on each side. u tends to 0 at infinity.
    left = -.5/(rate+.2*z)
    right = .5/(rate-.2*z)
    step = (right-left)/pieces
    tilt = np.sqrt(.96)*z
    da = abs(tilt)*(abs(model.e)+abs(model.b-model.a))
    allowance = step/2*(2*da+.48*z**2*abs(model.other))
    low, high = np.ones(len(z)), np.zeros(len(z))
    for k in range(pieces):
        u = left+(k+.5)*step
        t = tilt*u
        a = (model.a+t*model.e+t**2*model.b)/(1+t**2)
        b = (model.a+model.b-a)*np.exp(1j*(.6*z-.48*z**2*u))+model.other
        lo, hi = triangle(a, b, model.high)
        low = np.minimum(low, lo)
        high = np.maximum(high, hi)
    return (np.where(outside, 0., np.maximum(0., low-allowance)**2),
            np.where(outside, 1., np.minimum(1., high+allowance)**2))


def clipped(p, bands):
    lo, hi = bands
    return np.clip(p, lo-bounds.TOL, hi+bounds.TOL)


RISK = .001
RATES = (64., 8*np.pi, 4*np.pi, 2*np.pi, np.pi)


def score(p, bounds_, answers):
    q = clipped(p, bounds_)
    ids = p != q
    a, b = p[ids], q[ids]
    if not ((a > 0) & (a < 1) & (b > 0) & (b < 1)).all():
        raise ValueError('singular likelihood')
    evidence = (logit(a)-logit(b))@answers[ids]+np.log((1-a)/(1-b)).sum()
    return dict(informative=int(ids.sum()), log_evidence=evidence.tolist())


def measure(data):
    model = response.Response(data)
    p = model.probability(*bounds.calibration()['spindle'])
    decisions = []
    remaining = np.ones(data['answer'].shape[1], bool)
    for rate in RATES:
        interval = fast_band(model, rate)
        point = score(p, interval, data['answer'])
        remaining &= np.array(point['log_evidence']) > np.log(1/RISK)
        decisions.append(dict(rate=rate, **point, excludes=remaining.tolist()))
    return decisions
