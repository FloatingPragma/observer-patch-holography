"""Conditional timing charts for the two-way field comparisons."""
from itertools import product
import json
from math import log, pi

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.csgraph import shortest_path

from . import round_trip as rt
from .clock import HERE, LOW


def table(p):
    footprints = [p['face'], *p['ends']]
    incidence = abs(p['C'])
    distance = shortest_path((incidence.T@incidence) > 0, directed=False, unweighted=True)
    lags = np.array([[int(distance[a][:, b].min()) for b in footprints] for a in footprints])
    return footprints, lags, np.r_[0, p['k']]


def fronts(p, tape):
    footprints, d, dates = table(p)
    m, a, b = p['mesh'], p['sent'], p['returned']
    steps = int(max(dates)+d.max()+1)
    def rates(i, j):
        z, J = rt.inputs(p, i, j)
        return rt.predict(m, z, J[:steps])[0]
    recorded = rates(a, b)
    edges = []
    for i in range(4):
        other = rates(7-a, b) if i == 0 else rates(a, b ^ (4 >> (i-1)))
        for j, corners in enumerate(footprints):
            if i == j:
                continue
            k = dates[i]+d[i, j]
            if not np.array_equal(recorded[:k, corners], other[:k, corners]):
                raise ValueError('dependence earlier than graph bound')
            A, B = recorded[k, corners], other[k, corners]
            gap = float(np.linalg.norm(A-B)/np.sqrt(3))
            if gap < 1.e-9:
                raise ArithmeticError('unresolved predicted onset')
            y = tape['rate'][k, corners]
            edges.append(dict(pair=[i, j], write=int(k+1), gap_sd=gap,
                              gain=float(np.sum((y-(A+B)/2)*(A-B))/3)))
    return edges


def gram(d2):
    return (d2[:1, 1:]+d2[1:, :1]-d2[1:, 1:])/2


def aperture(d):
    delta = d[:, None, :]-d[:, :, None]-d[None, :, :]
    triples = np.argwhere(delta > 0)
    if not len(triples):
        raise ValueError('no triangle obstruction')
    # For a uniform half-period correction per endpoint the flat
    # centred Gram matrix still has a negative eigenvalue.
    corrected = d+1-np.eye(len(d))
    return dict(violations=triples.tolist(), largest=int(delta.max()),
                eigenvalues=np.linalg.eigvalsh(gram(corrected**2)).tolist())


def cycle(d, dates):
    """Test hypotheses of the two strict inequalities in Fringes.lean."""
    for i, j in ((1, 2), (1, 3), (2, 3)):
        if dates[i] < dates[j] and d[0, i] == d[0, j] <= d[i, j]:
            return dict(type='cycle', relays=[i, j])
        if dates[i] == dates[j] and d[0, i] == d[0, j]:
            k, = set((1, 2, 3))-{i, j}
            if dates[k] < dates[i] and d[k, i] != d[k, j]:
                return dict(type='strict', relays=[i, j, k])
    raise ValueError('no epoch contradiction found')


def chart(d, dates):
    """Construct a 3D fit within 0.45 write. Interpolate to a planar one."""
    idx = np.triu_indices(4, 1)
    signs = np.array(list(product((-1, 1), repeat=6)))
    options = d[idx]+.45*signs
    def square(items):
        m = np.zeros((4, 4))
        m[idx] = items
        return m+m.T
    margin = [np.linalg.eigvalsh(gram(square(v**2)))[0] for v in options]
    if max(margin) <= 0:
        raise ArithmeticError('no positive Gram matrix')
    fit = square(options[np.argmax(margin)]**2)
    def spectrum(t):
        return np.linalg.eigh(gram((1-t)*d**2+t*fit))
    zero = brentq(lambda t: spectrum(t)[0][0], 0., 1.)
    result = {}
    for n, t in ((2, zero), (3, 1.)):
        w, V = spectrum(t)
        if w[-n] < 1.e-7 or (n == 2 and abs(w[0]) > 1.e-9):
            raise ArithmeticError('wrong dimension')
        pos = np.vstack((np.zeros(n), V[:, -n:]*np.sqrt(w[-n:])))
        for c in range(n):
            if pos[np.argmax(abs(pos[:, c])), c] < 0:
                pos[:, c] *= -1
        length = np.linalg.norm(pos[:, None]-pos[None, :], axis=-1)
        errors = {}
        for h in (0., .0001, -.0001):
            times = length if h == 0 else -np.log1p(-h*np.exp(h*dates[:, None])*length)/h
            errors[str(h)] = float(abs(times-d).max())
        if max(errors.values()) >= .5:
            raise ValueError('trial exceeds half a write')
        result[str(n)] = dict(positions=pos.tolist(), interpolation=float(t), errors=errors)
    return result


def trial(p, tape):
    _, d, dates = table(p)
    return dict(epochs=dates.tolist(), lags=d.tolist(), front=fronts(p, tape),
                stationary=aperture(d), expanding=cycle(d, dates), charts=chart(d, dates))


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    out = {}
    for k, v in book.items():
        info, tape, _ = rt.receive(k, v['receipts'])
        _, p = rt.prepare(info, tape['lo']-tape['hi'])
        if p:
            out[k] = trial(p, tape)
    h = 2*pi*LOW/log(3)
    return dict(histories=out, max_sd=max(v['gap_sd'] for r in out.values() for v in r['front']),
                causal_bound=dict(flat=rt.END/2, ordinary=-np.expm1(-h*rt.END)/(2*h),
                                  slow=-np.expm1(-.0001*rt.END)/.0002))


if __name__ == '__main__':
    result = report()
    (HERE/'relay_range.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['max_sd'], result['causal_bound'])
