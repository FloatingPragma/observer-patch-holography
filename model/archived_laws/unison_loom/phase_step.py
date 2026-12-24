"""Test the phase step with electric and trace reports alone and arbitrary real heights."""
import json
import numpy as np

from .phase_records import HERE, group
from .phase_copies import eligible


def prev(x):
    # Central electric signal before the first commitment is zero by preparation.
    return np.concatenate((np.zeros_like(x[:1]), x[:-1]))


def inputs(d, mode):
    b = d.doublet
    y = b[1:]*b[:-1].conj()
    c, o = d.close[:-1], d.opening[1:]
    if mode in ('step', 'lag'):
        def meter(x, selector):
            if mode == 'step':
                return y*np.sin(selector/6), x/2
            z = y*np.exp(1j*x/6)
            return z*np.sin((selector-prev(selector))/6), (prev(x)-x)/6
        return [meter(c, o), meter(o, c)]
    if mode == 'gain':
        f = d.gains[:-1]
    elif mode == 'last':
        both = (d.mesh.slot == 2).all(axis=1)
        odd = eligible(d, 13)[1]
        f = ((d.offers[:-1].astype(float)-.5)*odd[:-1])*both
    else:
        raise ValueError(mode)
    j = f @ d.C
    # Omit the fresh part of the turn only. Keep the same electric readings.
    return [(y*np.exp(1j*(c+o)/12)*j, -j/6)]


def score(z, x, theta):
    return np.imag(z*np.exp(1j*theta*x)).sum(1)


def standardized(v):
    return float(v.sum()/np.linalg.norm(v)) if np.any(v) else 0.


def cutoff(channels, alpha):
    return np.sqrt(2*np.log(4*channels/alpha))


def exact(channels, theta):
    ratios = [standardized(score(z, x, theta)[k]) for k, z, x in channels]
    # Two signs of the deviation per channel and parity.
    return dict(ratios=ratios, tail=min(1., float(2*len(ratios)*np.exp(-.5*max(np.square(ratios))))))


def masks(series, address):
    def select(d, n):
        a = np.arange(len(d.stock)-1)
        if address == 'through24':
            return a < 23
        if address == 'after24':
            return a >= 23
        if address == 'omit_longest':
            return np.full_like(a, n != 0, dtype=bool)
        return np.ones_like(a, dtype=bool)
    return np.concatenate([select(d, i) for i, d in enumerate(series)])


def cells(z, x, lo, hi, count):
    # Bound a vector of sums in each interval by a second-order remainder.
    # v changes by at most width * |v'| + width^2 * sum |z x^2| / 2.
    half = (hi-lo)/(2*count)
    first = z*np.exp(1j*(lo+half)*x)
    factor = np.exp(2j*half*x)
    second = np.sum(np.abs(z)*x*x, axis=1)
    value = np.empty((count, len(x)))
    eps = np.empty_like(value)
    for j in range(count):
        value[j] = first.imag.sum(1)
        eps[j] = half*(abs((first.real*x).sum(1))+half*second)+1.e-7
        first *= factor
    return value, eps


def regions(channels, lo, hi, count, alpha):
    keep = np.ones(count, bool)
    for indices, v, e in channels:
        a, b = v[:, indices], e[:, indices]
        keep &= abs(a.sum(1))-b.sum(1) <= cutoff(len(channels)//2, alpha)*(
            np.linalg.norm(a, axis=1)+np.linalg.norm(b, axis=1))
    edges = np.linspace(lo, hi, count+1)
    return edges[np.flatnonzero(np.diff(np.r_[False, keep, False]))].reshape(-1, 2).tolist()


def run(series, mode, count=1200):
    if mode == 'step':
        points, bounds = (-1/3, 0., 1/3, 2/3), (-1., 1.)
    else:
        points, bounds = (0., 1.), (0., 1.)
    data = [inputs(d, mode) for d in series]
    parity = np.concatenate([np.arange(len(d.stock)-1) % 2 for d in series])
    rows = {}
    for local in (False, True):
        if local and mode in ('gain', 'last'):
            continue
        channels = []
        grid = []
        for pair in zip(*data, strict=True):
            z, x = (np.vstack([m[:, d.local] if local else m
                               for m, d in zip(parts, series, strict=True)])
                    for parts in zip(*pair, strict=True))
            regions_data = cells(z, x, *bounds, count)
            channels.extend((parity == i, z, x) for i in (0, 1))
            grid.extend((parity == i, *regions_data) for i in (0, 1))
        for address in (['home'] if local else ['all', 'through24', 'after24', 'omit_longest']):
            take = masks(series, address)
            if take.sum() < 2:
                continue
            cs = [(i & take, z, x) for i, z, x in channels]
            gs = [(i & take, v, e) for i, v, e in grid]
            rows[address] = dict(pairs=int(take.sum()*channels[0][1].shape[1]),
                                 trials={str(t): exact(cs, t) for t in points},
                                 outer=regions(gs, *bounds, count, .05),
                                 joint=regions(gs, *bounds, count, .05/4))
    return rows


def read():
    out = {}
    for level in [1, 2]:
        readings = group(level)
        out[str(level)] = {}
        for mode in ['step', 'lag', 'gain', 'last']:
            out[str(level)][mode] = run(readings, mode)
    return out


if __name__ == '__main__':
    doc = read()
    (HERE/'phase_step.json').write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n')
    for lev, result in doc.items():
        for mode, panels in result.items():
            for tag, x in panels.items():
                print(lev, mode, tag, x['pairs'], [round(r['tail'], 8) for r in x['trials'].values()],
                      np.round(x['outer'], 4).tolist())
