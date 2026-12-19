"""Delay predictions and comparisons that allow a different response at every lag."""
import json

import numpy as np
from scipy.optimize import isotonic_regression, minimize
from scipy.special import expit

from . import spread
from .clock import HERE

RATES = (0.0025, 0.005, 0.01, 0.02, 0.05)
RULERS = ('chord', 'arc', 'steps')
GRID = (0., *RATES, *(-g for g in RATES))


def pairs(p, ruler, g):
    """Explicit nonnegative pairs, each ordered at g and at all faster rates."""
    d = getattr(p, ruler)
    scale = 1 if ruler == 'steps' else .29
    test = expit((p.lag-12-3.5*d/scale)/5)
    order = np.log(d)+g*p.k
    for t in range(1, spread.LAGS):
        ix = np.flatnonzero(p.lag == t)
        ix = ix[np.argsort(order[ix], kind='stable')]
        w = test[ix]-isotonic_regression(test[ix], increasing=False).x
        # Transport negative to positive mass in order. Keep only checked
        # pairs. The inference does not rely on exact floating point pooling.
        minus, plus = ix[w < -1.e-10], ix[w > 1.e-10]
        if not len(minus) or not len(plus):
            continue
        m, a = np.cumsum(-w[w < -1.e-10]), np.cumsum(w[w > 1.e-10])
        cuts = np.sort(np.r_[0., m, a])
        widths = np.diff(cuts)
        use = (widths > 1.e-10) & (cuts[1:] <= min(m[-1], a[-1]))
        mid = (cuts[:-1]+widths/2)[use]
        i, j = minus[m.searchsorted(mid)], plus[a.searchsorted(mid)]
        ok = (order[j] > order[i]+1.e-8) & (d[i] > d[j]) & (g*(p.k[j]-p.k[i]) > 0)
        yield i[ok], j[ok], widths[use][ok]


def order_weights(p, ruler, g):
    w = np.zeros_like(p.y)
    for i, j, mass in pairs(p, ruler, g):
        np.add.at(w, i, -mass)
        np.add.at(w, j, mass)
    return w


def limits(panels, all_rows):
    result = {}
    for ruler in RULERS:
        table = {}
        for g in GRID[1:]:
            w = np.concatenate([order_weights(p, ruler, g) for p in panels])
            total = w.clip(min=0).sum()
            table[str(g)] = spread.contrast(all_rows, w/total) if total > 0 else None
        result[ruler] = table
    return result


def curve(x, g, t, k, d):
    """Half-rise delay plus a common logistic response. Units at label 8."""
    amplitude, wait, width, slope = x
    path = d*np.exp(g*(k-8))
    arg = 1-g*slope*path
    travel = slope*path if g == 0 else -np.log(np.maximum(arg, 1.e-30))/g
    z = (t-wait-travel)/width
    f = np.where(arg > 0, expit(z), 0.)
    r = amplitude*f*(1-f)/width
    return amplitude*f, np.array([f, -r, -r*z, -r*path/np.maximum(arg, 1.e-30)])


def train(p, ruler, g):
    d = getattr(p, ruler) if ruler != 'none' else np.zeros_like(p.arc)
    cells, ix, n = np.unique(np.column_stack([p.lag, p.k, d]), axis=0,
                             return_inverse=True, return_counts=True)
    y = np.bincount(ix, p.y)

    def loss(x):
        m, der = curve(x, g, *cells.T)
        return np.sum(m*(n*m-2*y))/len(p.k), 2*(der@(n*m-y))/len(p.k)

    start = [.75, 12., 5., dict(steps=3.5, none=0.).get(ruler, 12.)]
    sol = minimize(loss, start, jac=True, method='L-BFGS-B',
                   bounds=((.1, 2), (0, 50), (1, 30), (0, 50)),
                   options={'ftol': 1.e-14, 'gtol': 1.e-10})
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.x.round(5)


def difference(p, ref, alt):
    w = alt-ref
    return dict(extra=float(w@(alt+ref-2*p.y)), se=2*spread.uncertainty(p, w))


def predictions(train_set, test):
    steady = train(train_set, 'arc', 0.)
    base = curve(steady, 0., test.lag, test.k, test.arc)[0]
    out = {}
    for ruler in ('none', *RULERS):
        d = getattr(test, ruler) if ruler != 'none' else np.zeros_like(test.arc)
        out[ruler] = {}
        for g in (GRID if ruler != 'none' else [0.]):
            fit = train(train_set, ruler, g)
            alt = curve(fit, g, test.lag, test.k, d)[0]
            out[ruler][str(g)] = dict(fit=fit.tolist(), **difference(test, base, alt))
    reverse = curve(steady, 0., test.lag, test.k, np.pi-test.arc)[0]
    out['reverse'] = difference(test, base, reverse)
    out['full'] = difference(test, base, test.guide)
    return out


def report(entries):
    rows = [p for _, p, _ in entries.values()]
    test = spread.combine(rows[2:])
    return dict(histories=spread.summary(entries),
                held=predictions(spread.combine(rows[:2]), test),
                order=limits(rows, spread.combine(rows)))


if __name__ == '__main__':
    result = report(spread.collect())
    (HERE/'spread_time.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['held']['arc']['0.0'], result['held']['none'])
