"""An independent timing comparison using signs wholly inside the intervals."""

import json
import numpy as np

from .. import clock
from ..registration import fresh, predict
from . import ratio, stations

NATIVE = np.array([[clock.LOW, clock.LOW*clock.RHO], [0., clock.LOW]])
RATES = {'stop': 0., **{str(p): 4.**(p-1) for p in ratio.POWERS}}


def calibration():
    frozen = json.loads((predict.HERE/'learned.json').read_bytes())
    return np.array([frozen[a]['constant']['angles'] for a in fresh.ARMS])


def probabilities(d, pair):
    return np.stack([abs(clock.amplitude(d, *angles))**2 for angles in pair], axis=1)


def scores(d, signs):
    """The reference has its earlier calibration. Bound the observed rival from above."""
    ref = np.stack([predict.predict(d, a) for a in calibration()], axis=1)
    if signs.shape != ref.shape or not np.isin(signs, [-1, 1]).all():
        raise ValueError('invalid sign')
    score = np.where(signs > 0, ref, 1-ref)
    result = {}
    for name, rate in RATES.items():
        p = probabilities(d, rate*NATIVE)
        if not (np.isfinite(p).all() and (p <= 1+1.e-8).all()):
            raise ArithmeticError('bad probability')
        q = np.maximum(0., np.where(signs > 0, p, 1-p))+1.e-9
        result[name] = np.log(score/q)
    return result


def enclosed(d, a, b):
    """Write equals final opening plus one. The earlier close a is excluded."""
    return (d['write']-d['age'] > a) & (d['write'] <= b+1)


def compare(records, short, long):
    if long != 4*short:
        raise ValueError('unregistered ratio')
    sites = sum(r['sites'] for r in records)
    d, moved, signs = [np.concatenate(v) for v in zip(
        *(r['angular'] for r in records), strict=True)]
    likelihood = scores(d, signs)
    result = {}
    for order in stations.ORDERS:
        for i, (a, b) in enumerate(stations.intervals(short, long, order)):
            use = enclosed(d, a, b)
            total = (b-a)*sites
            covered = int(d['age'][use].sum())
            if covered > total:
                raise ArithmeticError('reused opening')
            summary = dict(signs=int(use.sum()), moved=int(moved[use].sum()),
                           openings=total, covered=covered, uncovered=total-covered)
            for name, values in likelihood.items():
                if name != 'stop' and (order == 'equal' or i):
                    continue
                log = values[use].sum(axis=0)
                summary[name] = dict(log=log.tolist(), reject=(log >= ratio.LIMIT).tolist())
            result[order+('-S' if i else '-L')] = summary
    return result
