"""Can two different meters decode the same choice on the same distant contacts?"""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom, chi2

from ...unison_loom import balance
from ..paired_signals import choice, read
from . import meters

LAGS = np.arange(2, choice.LONG+1)


def direction(positive, negative, b):
    """Aim from the two alternatives. Never use the actual choice."""
    def central(v):
        return ((2*v[1:, :, 1]-3*v[1:, :, 3])/5)@b.T
    p, q = central(positive), central(negative)
    common = p+q
    d = (p-q)/2
    norm = np.sum(common**2, axis=1, keepdims=True)
    coef = np.divide(np.sum(common*d, axis=1, keepdims=True), norm,
                     out=np.zeros_like(norm), where=norm > 0)
    d -= common*coef
    length = np.linalg.norm(d, axis=1, keepdims=True)
    return np.divide(d, length, out=np.zeros_like(d), where=length >= 1.e-4)


def covariance(w, b):
    """Closings count twice with opposite signs in adjacent reports."""
    diag = 6*np.sum(w*w, axis=1)
    side = -3*np.sum(w[1:]*w[:-1], axis=1)
    electric = np.diag(diag)+np.diag(side, 1)+np.diag(side, -1)
    loops = np.diag(3*balance.ALPHA*np.sum((w@b)**2, axis=1))
    return electric, loops


def measure(pair, info, tape, signs, ledger):
    u, t, e = pair
    bits = tape['lo'] > tape['hi']
    contrast = tape['lo'][0]-tape['hi'][0]
    forecasts = choice.hypotheses(info, contrast, pair, ledger, bits[t, e], second=bits[u, e])
    _, _, f, _, _, _, _, c, z, B = balance.observations(info, tape, signs)
    groups = list(meters.groups(info, B, e))
    for k, p, q in forecasts:
        send = 'first' if k == t else 'repeat'
        for band, _, edges in groups:
            b = B[edges]
            w = direction(p, q, b)
            s = slice(k+2, k+choice.LONG+1)
            np.testing.assert_array_equal(f[s, edges], ledger[s, edges])
            electric = ledger[s, edges]-np.diff(c[k+1:s.stop, edges], axis=0)
            loops = z[s]@b.T
            readings = np.array([np.sum(w*x, axis=1) for x in (electric, loops)])
            sign = 2*int(bits[k, e])-1
            yield send+'_'+band, (sign*readings, covariance(w, b))


def centroid(trace, cov):
    """Fieller inversion on two correlated moments. Report the convex hull."""
    if not cov.any():
        return None
    h = np.stack([np.ones(len(trace)), LAGS])
    value, moment = h@trace
    v = read.Z**2*(h@cov@h.T)
    a = value**2-v[0, 0]
    b = moment*value-v[0, 1]
    d = b*b-a*(moment**2-v[1, 1])
    if a <= 0 or d < 0:
        return None
    return [float((b-np.sqrt(d))/a), float((b+np.sqrt(d))/a)]


def score(rows, cov):
    trace = rows.sum(axis=0)
    hits = int((rows.sum(axis=1) > 0).sum())
    return dict(hits=hits, tail=float(binom.sf(hits-1, len(rows), .5)),
                signed=float(trace.sum()), sd=float(np.sqrt(cov.sum())),
                centroid=centroid(trace, cov))


def compare(group):
    traces, errors = zip(*group, strict=True)
    x, y = np.asarray(traces).transpose(1, 0, 2)
    a, b = np.sum(errors, axis=0)
    delta = (x-y).sum(axis=0)
    active = np.diag(a+b) > 0
    if not active.any() or delta[~active].any():
        raise ValueError('invalid comparison')
    cov = (a+b)[np.ix_(active, active)]
    stat = delta[active]@np.linalg.solve(cov, delta[active])
    agreement = dict(chi2=float(stat), df=int(active.sum()), tail=float(chi2.sf(stat, active.sum())))
    return dict(electric=score(x, a), loops=score(y, b), equality=agreement)


def report(root, arm):
    sample = defaultdict(list)
    for _, *data in meters.sample(root, arm):
        for name, result in measure(*data):
            sample[name].append(result)
    return {name:compare(group) for name, group in sample.items()}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    base = parser.parse_args().root
    print(json.dumps({arm:report(base, arm) for arm in ('spindle', 'javascript')},
                     indent=2, allow_nan=False))
