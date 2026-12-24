"""Forecast with passive extraction of thermal fluctuations and no mean restoration."""
import json
from math import log

import numpy as np

from . import spacing, thermal
from .clock import HERE
from ..unison_loom import surface, surface_forecast as forced


def fractions(k, alpha, u, q=1):
    theta = 2*np.arcsin(k/6)
    e = k/(6*q*np.cos(theta/2)*np.tanh(theta/(2*u)))
    if np.any(e > 1) or np.any(e > alpha):
        raise ValueError('not enough detector variance')
    return e, e/alpha


def predict(d, m, extract, restore=False):
    rad_p, rad_g = [np.sqrt(1-e) for e in extract]
    k = d['k']
    x, p = d['x0'].copy(), np.zeros_like(k)
    restored = []
    means = []

    def after(factor, a, b):
        # Explicitly count the displacement needed to restore the old means.
        restored.append(float(((1-factor)**2*(a*a+b*b)).sum()))
        return (a, b) if restore else (a*factor, b*factor)

    for i, magnetization in enumerate(m):
        means.append(p)
        x, p = after(rad_p, x, p)
        means.append(k*x+magnetization)
        x, p = after(rad_g, x, p)
        p = p+d['j'][i]-(k*x+magnetization)*k/3
        x = x+p/3
        means.append(p)
        x, p = after(rad_p, x, p)
    return np.asarray(means), sum(restored)


def result(key, row):
    info, tape, _, receipts = spacing.receive(HERE/'records'/key)
    if receipts != row['receipts']:
        raise ValueError('incorrect delivery')
    b, residual = thermal.band_inputs(info, tape)
    d = dict(**b, **surface.forcing(info, tape, b))
    m = forced.drive(info, tape['lo']-tape['hi'], {k:d[k] for k in ('k','j','V','sgn','x0')})
    forecast = forced.oscillator(d, m)
    k, alpha = d['k'], d['alpha']
    eta = fractions(k, alpha, thermal.NOMINAL)
    restored, amount = predict(d, m, eta, True)
    if not np.allclose(restored, forecast, atol=1.e-11, rtol=0):
        raise ValueError('compensation control failed')
    out = {}
    for name, ratios in [('passive', eta), ('tenth', [e/10 for e in eta]),
                         ('hundredth', [e/100 for e in eta]), ('none', [0*e for e in eta])]:
        other = predict(d, m, ratios)[0]
        delta = (other-forecast)/np.sqrt(3)
        delta[1::3] /= np.sqrt(alpha)
        loss = .5*delta**2-residual*delta
        out[name] = dict(loss=float(loss.sum()), expected=float(.5*(delta**2).sum()),
                         channels=loss.reshape(len(m), 3, 8).sum((0,2)).tolist())
    ceiling = np.arcsin(k/6)/np.arctanh(k/(6*alpha*np.sqrt(1-(k/6)**2)))
    return dict(n=residual.size, electric=eta[0][[0,3]].tolist(), loop=eta[1][[0,3]].tolist(),
                u_limit=float(ceiling.min()), restoration_squared=amount, comparisons=out)


if __name__ == '__main__':
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    data = {key: result(key, row) for key, row in manifest.items()}
    (HERE/'extraction.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for key, row in data.items():
        print(key, *[round(x['loss'], 4) for x in row['comparisons'].values()])
