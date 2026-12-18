"""Separate a home hand's turn during a quiet write from its turn at a trigger."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import archive, holding

RISK = .001
THETA = np.pi/6
NAMES = ('vacancy', 'single', 'double')


def observed(table):
    if (table.ndim != 2 or table.shape[1] != 4 or not table.any()
            or np.any(table < 0) or table.dtype.kind not in 'iu'):
        raise ValueError('need nonnegative sign counts')
    n, tag = np.nonzero(table)
    return n, tag*np.pi/2, table[n, tag]


def logscore(events, rate, trigger):
    n, basis, count = events
    z = np.cos((n*rate+trigger+basis)/2)
    with np.errstate(divide='ignore'):
        return float(2*(np.log(abs(z)) @ count))


def upper(events, rates, triggers, w, h):
    """Sum tangent slopes before maximizing over the common rectangle."""
    n, basis, count = events
    bend = .25*(w*n+h)**2
    weighted = n*count
    out = []
    step = max(1, min(2048, 262144//len(n)))
    for k in range(0, len(rates), step):
        take = slice(k, k+step)
        x = rates[take, None]*n + triggers[take, None]+basis
        center = (1+np.cos(x))/2 + bend + 1.e-12
        slope = np.where(center >= 1, 0., -.5*np.sin(x)/center)
        value = np.log(np.minimum(1., center)) @ count
        out.append(value + w*abs(slope @ weighted) + h*abs(slope @ count))
    return np.concatenate(out)


def arcs(c, half):
    v = np.unique(c)
    groups = np.split(v, np.flatnonzero(np.diff(v) > half*2.01)+1)
    return [[float(a[0]-half), float(a[-1]+half)] for a in groups]


def cover(table):
    events = observed(table)
    n, basis, count = events
    dark = (n+1+3*np.rint(basis/(np.pi/2)).astype(int)) % 12 == 6
    stats = dict(count=int(count.sum()), exposed=int(count[n > 0].sum()),
                 contradictions=int(count[dark].sum()))
    if dark.any():
        # A miss refutes the exact forecast. Its likelihood ratio then
        # gives no exclusions at all. Keep the failed detector reading.
        full = [[-np.pi, np.pi]]
        return dict(**stats, arcs=full, trigger=full)
    reference = logscore(events, THETA, THETA)
    floor = reference + np.log(RISK)-1.e-6
    scale = max(1., np.sqrt((n*n @ count)/count.sum()))
    depth = max(4, int(np.ceil(np.log2(3*np.sqrt(count.sum())))))
    steps = 2*depth+int(np.ceil(np.log2(scale)))
    r, k = np.array([0.]), np.array([0.])
    w = h = np.pi
    for _ in range(steps):
        if w*scale > h:
            w /= 2
            r, k = np.r_[r-w, r+w], np.tile(k, 2)
        else:
            h /= 2
            r, k = np.tile(r, 2), np.r_[k-h, k+h]
        keep = upper(events, r, k, w, h) >= floor
        r, k = r[keep], k[keep]
        if not len(k):
            raise ArithmeticError('lost the reference')
    return dict(**stats, arcs=arcs(r, w), trigger=arcs(k, h))


def price(panel):
    """Principal-branch contrasts only when each projected set is a single interior band."""
    bands = [panel[k]['arcs'] for k in NAMES]
    if any(len(x) != 1 or x[0][0] <= 0 or x[0][1] >= np.pi for x in bands):
        return None
    v, s, d = [x[0] for x in bands]
    return dict(even=[(v[0]+d[0])/2-s[1], (v[1]+d[1])/2-s[0]],
                odd=[(d[0]-v[1])/2, (d[1]-v[0])/2])


def contrast(pairs, hits):
    """Lower limit on the mean oriented difference of plus probabilities."""
    if not 0 <= hits <= pairs:
        raise ValueError('invalid match count')
    if not pairs or hits != pairs:
        return -1.
    return float(2*np.exp(np.log(RISK)/(2*pairs))-1)


def results(cases, hist):
    levels = {}
    for level, counts in hist.items():
        subset = [v for k, v in cases.items() if k.startswith(f'L{level}-')]
        if len(subset) != 4 or sum(v['signs'] for v in subset) != counts.sum():
            raise ValueError('incomplete level')
        tests = {}
        for label in ('one', 'vacancy', 'double'):
            totals = {k:sum(v[label][k] for v in subset) for k in ('eligible', 'pairs', 'hits')}
            totals['contrast'] = contrast(totals['pairs'], totals['hits'])
            tests[label] = totals
        panel = {k:cover(x) for k,x in zip(NAMES, counts, strict=True)}
        levels[level] = dict(matches=tests, phases=panel, shifts=price(panel))
    return dict(quiet=archive.QUIET, paired=archive.PULSE, risk=RISK, levels=levels, cases=cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    print(json.dumps(results(*holding.read(parser.parse_args().root)), indent=2, allow_nan=False))
