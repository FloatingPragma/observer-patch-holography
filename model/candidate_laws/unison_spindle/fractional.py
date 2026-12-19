"""Compare fixed local readings at fractional delays on the supplied round chart."""
import json

import numpy as np
from scipy.special import ndtr

from . import centre_delay as delay, two_centres as tc
from .clock import HERE

H = .0001
RATES = (0., H, -H)


def earlier(later, length, rate):
    """Invert eta(earlier) = eta(later) - length."""
    if rate == 0:
        return later-length
    return later-np.log1p(rate*length*np.exp(rate*later))/rate


def grid(length):
    labels = np.arange(tc.T)
    dates = np.array([earlier(labels, length, rate) for rate in RATES])
    keep = np.all((dates >= 0) & (dates <= tc.T-1), axis=0)
    weights = np.maximum(1.-abs(dates[:, keep, None]-labels), 0.)
    return labels[keep], dates[:, keep], weights


def distinguish(m, change):
    """Signal separation and an upper bound allowing arbitrary per-write axes."""
    bound = float(np.linalg.norm(abs(change)@np.linalg.norm(m, axis=1)))
    return dict(bound=bound, best=float(ndtr(bound/2)))


def compare(rec, pick, level):
    """Project the complete difference on a fixed response forecast."""
    raw = rec['y']
    coeff = np.zeros_like(raw)
    count = 0
    rows = []
    for i in np.flatnonzero(pick):
        arm = rec['design']['round_shift'][i]
        b = int(arm >= 0)
        a = 1-b
        late, dates, w = grid(abs(arm))
        W = w[level]
        u = rec['u'][i]
        model = rec['mu'][i]
        contrast = model[b, late]-W@model[a]
        # One term per late reading, then add every use of the early readings.
        coeff[b, late] += contrast[:, None]*u[b, late]
        coeff[a] -= (W.T@contrast)[:, None]*u[a]
        count += len(late)
        pair = rec['pair'][i, :, a]
        m = (pair[1]-pair[0])/np.sqrt(12.)
        sep = distinguish(m, W-w[0])
        sep.update(source=int(rec['design']['sources'][i]), early=tc.HOMES[a],
                   first_late=int(late[0]+1), drift=float(abs(dates[level]-dates[0]).max()),
                   response=float(contrast@contrast))
        rows.append(sep)
    # Same conditional noise variance on a disjoint Gaussian coordinate.
    known = rec['pair'][0, rec['bits'][0]]
    side = (coeff.reshape(2, tc.T, 6, 2)[..., ::-1]*[-1, 1]).reshape(raw.shape)
    return dict(terms=count, observed=float(np.sum(coeff*raw)),
                rotated=float(np.sum(side*(raw-known))),
                variance=float(3*np.sum(coeff**2)), rows=rows)


def trial(held, level):
    groups = [compare(rec, pick, level) for rec, pick in held]
    total = sum(d['observed'] for d in groups)
    sd = float(np.sqrt(sum(d['variance'] for d in groups)))
    rows = [r for d in groups for r in d['rows']]
    best = max(rows, key=lambda r: r['bound'])
    return dict(rate=RATES[level], terms=sum(d['terms'] for d in groups),
                score=total, sd=sd, z=total/sd, expected=sum(r['response'] for r in rows)/sd,
                rotated=sum(d['rotated'] for d in groups)/sd,
                drift=max(r['drift'] for r in rows), best=best['best'],
                median=float(np.median([r['best'] for r in rows])), groups=groups)


def report(entries):
    _, held = delay.split(entries)
    return [trial(held, i) for i in range(len(RATES))]


if __name__ == '__main__':
    result = report(tc.collect())
    (HERE/'fractional.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for row in result:
        print({k: v for k, v in row.items() if k != 'groups'})
