"""An electric impulse and a time-order comparison from local records alone."""

import numpy as np
from scipy.stats import norm

from ...unison_loom import balance, reader
from ..paired_signals import choice
from . import relay_signals as signals

CELLS = 4096


def skew(x):
    """Time difference with zero extension, centred on both sides."""
    core = x-x.mean(axis=0)
    d = np.zeros_like(core)
    d[:-1] += core[1:]
    d[1:] -= core[:-1]
    return d-d.mean(axis=0)


def moments(impulse, force, variance, count):
    """Sum sufficient products by the pre-whitening noise ratio."""
    u = impulse/np.sqrt(6.)
    v = count[:, None]*variance
    w = force/np.sqrt(v)
    return np.stack((np.sqrt(v/6.), w*w, u*w, u*u), axis=-1).reshape(-1, 4)


def sample(info, tape, z, actual):
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = -C*(2/abs(C).sum(axis=0))
    gains = choice.gains(reader.layout(info), actual)
    opening = (tape['lo']+tape['hi'])/2
    trace = tape['rate'][:, :, 1::2]@np.array([.4, -.6])
    result = {}
    for key, site, start, end in (('A', z.A, z.launch+1, z.back+1),
                                  ('B', z.B, z.release, z.release+1),
                                  ('before', z.A, z.release, z.local)):
        if end == start:
            continue
        if not 0 < start < end <= len(trace):
            raise ValueError('incomplete interval')
        edges = np.flatnonzero(D[site])
        corners = np.asarray(info['faces'][site])
        matrix = B[np.ix_(edges, corners)]
        if np.count_nonzero(matrix) != 6:
            raise ValueError('missing corner')
        values, axes = np.linalg.eigh((39/25)*(matrix@matrix.T))
        if abs(values[0]) > 1.e-10 or values[1] < .01:
            raise ValueError('unexpected local force rank')
        values, axes = values[1:], axes[:, 1:]
        t = np.arange(start, end)
        first = np.arange(0, len(t), 4)
        counts = np.diff(np.r_[first, len(t)])
        last = first+counts-1
        flux = gains[t][:, edges]
        close = tape['close'][t][:, edges]
        lo = opening[t][:, edges]
        impulse = (close[last]-lo[first]-np.add.reduceat(flux, first, axis=0))@axes
        u = (close-lo-flux)@axes/np.sqrt(6.)
        for lag in (0, 1):
            pressure = trace[t-lag][:, corners]@matrix.T@axes
            sums = np.add.reduceat(pressure, first, axis=0)
            products = moments(impulse, sums, values, counts)
            order = np.zeros(2)
            if key != 'B':
                w = pressure/np.sqrt(values)
                du, dw = skew(u), skew(w)
                order[:] = [np.sum(u*dw), np.sum(du**2+dw**2)]
            result[key+str(lag)] = (products, order)
    return result


def cover(products):
    """Outer cover. No angle or field value is optimized using the residual."""
    s, ww, uw, uu = products.T
    weights = s**2*(ww+uu)
    ds = weights.sum()/CELLS
    dv = (s*weights).sum()/CELLS
    keep = []
    scales, groups = np.unique(s, return_inverse=True)
    w, c, u = (np.bincount(groups, weights=v) for v in (ww, uw, uu))
    threshold = norm.isf(signals.RISK/2)
    for indices in np.array_split(np.arange(CELLS), 16):
        t = ((2*indices+1)/CELLS)[:, None]*scales
        score = np.sum(scales*((1-t*t)*c+t*(u-w))/(1+t*t), axis=1)
        var = np.sum(scales**2*(w+2*t*c+t*t*u)/(1+t*t), axis=1)
        limit = ds+threshold*np.sqrt(np.maximum(0., var+dv+1.e-8))
        keep.extend(indices[abs(score) <= limit+1.e-8].tolist())
    intervals = []
    for i in keep:
        if not intervals or intervals[-1][1] != i:
            intervals.append([i, i+1])
        else:
            intervals[-1][1] = i+1
    return [[2*a/CELLS, 2*b/CELLS] for a, b in intervals]


def report(records):
    out = {}
    for key in sorted({k for r in records for k in r}):
        rows = [r[key] for r in records if key in r]
        products, order = zip(*rows, strict=True)
        combined = np.concatenate(products)
        result = dict(starts=len(rows), blocks=len(combined)//2, gain=cover(combined))
        if not key.startswith('B'):
            stat, bound = np.sum(order, axis=0)
            standardized = float(stat/np.sqrt(bound)) if bound > 1.e-12 else 0.
            result.update(order=standardized, p_bound=float(2*norm.sf(abs(standardized))))
        out[key] = result
    return out
