"""An electric check after freezing the two possible transfer histories."""

import numpy as np
from scipy.stats import norm

from ...unison_loom import balance

RISK = .0008


def readings(info, tape, words, delta, trip):
    outward = balance.design(info)[0]
    means = (tape['lo']+tape['hi'])/2
    measured = {}
    for name, site, start in (('A', trip.A, trip.back), ('B', trip.B, trip.receive)):
        # delta is alternate minus actual. Orient toward the actual branch.
        sign = -int(delta[site, start])
        if abs(sign) != 1 or delta[site, start-1]:
            raise ValueError('missing change at the station')
        end = start
        while end < len(means) and delta[site, end] == -sign:
            end += 1
        if end == len(means) or delta[site, end] != 0:
            raise ValueError('no closing boundary')
        ids = np.arange(start-1, end)
        level = ((tape['close'][ids]+means[ids+1])/2)@outward[site]
        actual = words[site, ids, 2]//3 % 3
        midpoint = actual+.5*delta[site, ids]-info['initial_loads'][site]
        scores = sign*(level-midpoint)
        measured[name] = dict(n=end-start, early=float(scores[0]), first=float(scores[1]),
                              score=float(scores[1:].sum()))
    return measured


def randomization(values, *, two_sided):
    """Condition on unoriented pairs and flip once per independent settlement."""
    values = np.asarray(values)
    size = np.linalg.norm(values)
    z = float(values.sum()/size) if size else 0.
    tail = 2*np.exp(-z*z/2) if two_sided else np.exp(-max(z, 0.)**2/2)
    return dict(total=float(values.sum()), z=z, bound=float(min(1., tail)))


def summary(measured):
    out = {}
    for label in ('A', 'B'):
        items = [row[label] for row in measured]
        n = sum(r['n'] for r in items)
        if not n:
            out[label] = None
            continue
        scored = randomization([r['score'] for r in items], two_sided=False)
        early = randomization([r['early'] for r in items], two_sided=True)
        # Each home reads three edges. Each average uses two independent
        # variance-three readings. Only distinct closes enter within a home.
        gain = 2*scored['total']/n
        error = 2*norm.isf(RISK/2)*np.sqrt(4.5/n)
        out[label] = dict(histories=len(items), closes=n, signal=scored, early=early,
                          gain=gain, interval=[float(gain-error), float(gain+error)])
    return out
