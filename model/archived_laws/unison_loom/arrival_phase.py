"""Does the central phase on a transported hand depend only on the receiving clock?"""
import json

import numpy as np
from scipy.optimize import minimize

from . import travel
from .clock_fit import plus

ANGLE = np.pi/6


def sample(key):
    d, _, _, _, crossings, data = travel.prep(key)
    n = len(data)
    address = data['end']
    write = data['write']
    origin = data['origin']
    # Previous local reset at the receiving home. The active prefix includes
    # every trigger at all homes up through this point.
    order = np.lexsort((write, address))
    previous = np.zeros(n, int)
    same = address[order[1:]] == address[order[:-1]]
    previous[order[1:][same]] = write[order[:-1][same]]
    age = write-previous
    if np.any(age < 1) or np.any((age != data['age']) & (origin == address)):
        raise ValueError('inconsistent home interval')
    # The last write of a settlement has no next opening.
    stock = d.stock.copy()
    last = stock[-1].copy()
    i, j = d.mesh.pair.T
    flux = d.gains[-1].astype(int)
    np.add.at(last, i, flux)
    np.add.at(last, j, -flux)
    start = stock[write-1, origin]-1
    end = np.vstack((stock, last))[write, address]-1
    if np.any((start != end) & (end != 0)) or np.any((origin != address) & (crossings[:n] <= 0)):
        raise ValueError('broken charge route')
    tags = np.column_stack((age, start, end, crossings[:n])).astype(int)
    return data, tags


def observations():
    sets = [sample(k) for k in travel.KEYS]
    book = np.repeat(np.arange(len(sets)), [len(x) for x,_ in sets])
    return np.concatenate([x for x,_ in sets]), np.column_stack((book, np.vstack([v for _,v in sets])))


def forecast(rows):
    return plus(rows, ANGLE*rows['age'])


def design(rows):
    """Select a reference inside the receiver's disk, without using outcomes."""
    p = forecast(rows)
    X = np.column_stack((rows['cross'].real, rows['cross'].imag))
    base = rows['offset']

    def loss(w):
        q = base+X@w
        if np.any((q <= 0) | (q >= 1)):
            return 1.e10, np.zeros(2)
        return (-float(np.sum(p*np.log(q)+(1-p)*np.log1p(-q))),
                X.T@((q-p)/(q*(1-q))))

    first = np.array([np.cos(ANGLE), np.sin(ANGLE)])
    disk = dict(type='ineq', fun=lambda w:1-w@w, jac=lambda w:-2*w)
    fit = minimize(loss, first, jac=True, method='SLSQP', constraints=[disk],
                   options={'ftol':1.e-11})
    w = fit.x/max(1., np.linalg.norm(fit.x))
    return X, w


def score(rows, tags):
    """One free phase distribution per setting. The score includes optimization error."""
    if not len(rows) or len(tags) != len(rows):
        raise ValueError('wrong settings')
    _, group = np.unique(tags, axis=0, return_inverse=True)
    order = np.argsort(group.ravel(), kind='stable')
    blocks = np.split(order, 1+np.flatnonzero(np.diff(group.ravel()[order])))
    log_gain = error = drift = 0.
    used = 0
    for block in blocks:
        x = rows[block]
        if len(np.unique(x['age']%12)) < 2:
            continue
        X, w = design(x)
        p = forecast(x)
        q = x['offset']+X@w
        if not ((p>0) & (p<1) & (q>0) & (q<1)).all():
            raise ArithmeticError('singular detector')
        used += len(x)
        left = (p-q)/(q*(1-q))
        g = X.T@left
        error += max(0., np.linalg.norm(g)-g@w)
        drift += np.sum(abs(left))
        log_gain += np.where(x['plus'], np.log(p/q), np.log((1-p)/(1-q))).sum()
    return dict(count=len(rows), used=used, log_gain=float(log_gain),
                bound=float(log_gain-error-1.e-6), cost=float(error),
                drift=float(drift))


def compare(rows, tags):
    _, _, start, end, _ = tags.T
    move = rows['origin'] != rows['end']
    charge = move & (end != 0)
    panels = dict(charged=charge, vacancy=charge & (end < 0), double=charge & (end > 0),
                  single=move & (start == 0), lost=move & (start != 0) & (end == 0))
    result = {}
    for kind, selected in panels.items():
        x, group = rows[selected], tags[selected]
        base = score(x, group[:,:4])
        split = score(x, group)
        result[kind] = dict(delayed=int((x['age']>1).sum()), base=base, by_crossings=split)
    return result


if __name__ == '__main__':
    print(json.dumps(compare(*observations()), indent=2, allow_nan=False))
