"""Supplementary predictions on the original deliveries. No new acquisition."""
import json

import numpy as np

from ..unison_dwell.read import receive
from .balance import observations, ALPHA, S
from .law import HERE, BOOKINGS
from .score import observe, WINDOW


def reaction(info, tape, signs):
    """Extra field impulse per preceding hand sign around a home's first corner."""
    D, _, f, _, _, _, start, end, z, b = observations(info, tape, signs)
    curl = np.sign(b)
    if np.any(D@curl):
        raise ValueError("alternative changes charge")
    a = signs[:-1] @ curl[:, np.asarray(info["faces"])[:, 0]].T
    innovation = (end-start-f+z@b.T)[1:]
    return np.array([(a*innovation).sum(), (a*a).sum(),
                     (2*(a*a).sum()+ALPHA*((a@b)**2).sum())/S])


def channels(info, tape, signs):
    """The two trace losses and the magnitude-weighted determinant loss."""
    pred = observe(info, tape, signs)
    y = tape['rate'][:WINDOW]
    mu = pred['full']['loop']
    # Noise-debiased squares of individual coordinates. Calibrated variance
    # conditional on the design and nominal means.
    losses = []
    for n, sl, coef in [(3, slice(0,2), -1), (2, slice(2,4), -1), (0, slice(3,4), 2)]:
        k = float(n*n)
        x, m = y[:, :, sl], mu[:, :, sl]
        value = k+coef*np.sum(x*x-1/S, axis=2)
        mean = k+coef*np.sum(m*m, axis=2)
        var = coef**2*np.sum(2/S**2+4*m*m/S, axis=2)
        losses.append([value.size, value.sum(), mean.sum(), var.sum()])
    return np.array(losses)


def pool(rows):
    num, den, var = np.sum([r for r, _ in rows], axis=0)
    out = dict(extra_circulation=dict(estimate=num/den, se=np.sqrt(var)/den))
    for key, v in zip(('three', 'two', 'weighted_one'), np.sum([v for _, v in rows], axis=0)):
        n, total, pred, var = v
        out[key] = dict(n=int(n), read=total/n, predicted=pred/n, se=np.sqrt(var)/n)
    return out


def run():
    report = {}
    for l in (1, 2):
        table = {}
        for level, seed in BOOKINGS:
            if level != l:
                continue
            key = f'L{l}-{seed}'
            args = receive(HERE/'records'/key)[:3]
            table[key] = args[0]['passes'], (reaction(*args), channels(*args))
        longest = max(table, key=lambda k: table[k][0])
        report[str(l)] = dict(total=pool([v for _,v in table.values()]), omit=longest,
                              shorter=pool([v for k,(_,v) in table.items() if k!=longest]))
    return report


if __name__ == '__main__':
    (HERE/'comparison.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
