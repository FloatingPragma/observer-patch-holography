"""Between two message decisions, read the electric meter without the loop answers."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

from ...unison_loom import balance
from . import meters, predict, prefix

READINGS = ('accumulated', 'individual')


def apertures(info, sender):
    """Keep disjoint contact measurements. Both corners must be in the band."""
    incident = balance.loops(info, balance.design(info)[0]) != 0
    if not np.all(incident.sum(axis=1) == 2):
        raise ValueError('incomplete corner list')
    panels = dict(source=np.arange(len(incident)) == sender)
    for name, mask in prefix.groups(info, sender).items():
        panels[name] = incident[:, mask].sum(axis=1) == 2
    coverage = np.stack(list(panels.values()))
    if (coverage.sum(axis=0) > 1).any() or not coverage.any(axis=1).all():
        raise ValueError('overlap or missing meter')
    return panels


def readings(lo, hi, close, panel, start, end):
    """Zero-based marks. Sum the innovations strictly after start through end."""
    if not 0 <= start < end < len(lo):
        raise ValueError('invalid interval')
    new = slice(start+1, end+1)
    prev = slice(start, end)
    v = (lo[new, panel]+hi[new, panel])/2-close[prev, panel]
    if not np.all(np.isfinite(v)) or not v.shape[1]:
        raise ValueError('missing electrical readings')
    return dict(meters=v.shape[1], labels=end-start,
                accumulated=float(np.mean(v.sum(axis=0)**2)),
                individual=float(np.sum(v*v)/v.shape[1]))


def observe(info, tape, pair, record):
    u, t, e = pair
    if [t+1, u+1, e] != record['launch']:
        raise ValueError('wrong repeated contact')
    panels = apertures(info, e)
    result = {}
    for name, mask in panels.items():
        a, b = t, u
        if name != 'source':
            first, second = record['decisions'][name]['calibrated'][:2]
            if first is None or second is None:
                raise ValueError('no pair of decision marks')
            a += first[0]
            b += second[0]
        v = (tape['lo'], tape['hi'], tape['close'], mask, a)
        result[name] = readings(*v, b)
        if name == 'far':
            result['short'] = readings(*v, a+(b-a)//2)
    return result


def error_bound(numerator, denominator, risk=.001):
    """Upper bound on the mean log error at one-sided risk risk/2."""
    a, b = np.asarray(numerator)/2, np.asarray(denominator)/2
    if a.ndim != 1 or a.shape != b.shape or not len(a) or min(a.min(), b.min()) <= 0:
        raise ValueError('invalid degrees of freedom')

    def excess(t):
        log_moment = (gammaln(a+t)-gammaln(a)-t*np.log(a)
                      +gammaln(b-t)-gammaln(b)+t*np.log(b))
        return float((np.log(2/risk)+log_moment.sum())/(len(a)*t))

    # Every interior t gives a valid bound. Only the counts enter this choice.
    fit = minimize_scalar(excess, bounds=(1.e-7, b.min()-1.e-7), method='bounded')
    if not 0 < fit.x < b.min() or not np.isfinite(fit.fun):
        raise ArithmeticError('failure in the moment bound')
    return float(fit.fun+1.e-7)


def compare(cases, top, bottom):
    def series(arm, key):
        return np.array([row[arm][key] for row in cases.values()])

    def degrees(arm, mode):
        counts = series(arm, 'meters')
        return counts if mode == 'accumulated' else counts*series(arm, 'labels')

    labels = series(top, 'labels')/series(bottom, 'labels')
    result = dict(label_ratio=float(np.exp(np.log(labels).mean())))
    for mode in READINGS:
        n, m = degrees(top, mode), degrees(bottom, mode)
        ratio = series(top, mode)/series(bottom, mode)
        value = float(np.log(ratio).mean())
        low, high = value-error_bound(n, m), value+error_bound(m, n)
        span = np.exp([low, high])
        result[mode] = dict(raw=float(np.exp(value)), interval=span.tolist(),
                            per_label=(span/result['label_ratio']).tolist(),
                            samples=[int(n.sum()), int(m.sum())])
    return result


def comparisons(cases):
    return {top+'_over_'+bottom:compare(cases, top, bottom)
            for top, bottom in [('near', 'source'), ('far', 'source'),
                                ('far', 'near'), ('short', 'near')]}


def report(root):
    decisions = json.loads((predict.HERE/'prefix.json').read_bytes())
    out = {}
    for arm in ('spindle', 'javascript'):
        ref = decisions[arm]['cases']
        cases = {key:observe(info, tape, pair, ref[key])
                 for key, pair, info, tape, _, _ in meters.sample(root, arm)}
        if set(cases) != set(ref) or len(cases) != prefix.SAMPLE:
            raise ValueError('changed sample')
        out[arm] = dict(ratios=comparisons(cases), cases=cases)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), allow_nan=False, separators=(',', ':')))
