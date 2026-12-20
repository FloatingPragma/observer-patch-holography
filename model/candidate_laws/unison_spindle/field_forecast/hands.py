"""Calibrate hand rates on the two sets of electric receivers in the waveform test."""

import json

import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial as trial, trial_booking as booking

REFERENCE = clock.HERE/'registration'/'learned.json'
ANGLES = {'spindle': (clock.LOW, clock.LOW*clock.RHO), 'loom': (0., clock.LOW)}
LIMIT = np.log(4000)+.0001
LAST = 11


def stations(info, pair):
    contacts = reader.layout(info).pair
    a, b = [np.unique(contacts[d.edges]) for d in pair]
    if np.intersect1d(a, b).size:
        raise ValueError('station assigned to both sets')
    return {'inner': a, 'outer': b}


def reset_intervals(info, tape, mask, sites):
    """Trace all active intervals before attaching the two answers."""
    # The full receipt is unchanged. Limit just the path reader to these reports.
    if len(mask) < 12:
        raise ValueError('incomplete field window')
    ask = mask[:LAST]
    contrast = tape['lo'][:LAST]-tape['hi'][:LAST]
    data = clock.design(dict(info, passes=LAST), contrast, ask.astype(int))
    data['plus'] = False
    origin, _ = trial.routes(info, reader.layout(info), data, ask)
    prior = data['write']-data['age']-1
    use = prior >= 0
    if not mask[prior[use], origin[use]].all():
        raise ValueError('missing reset')
    return {name: data[use & np.isin(origin, addresses)] for name, addresses in sites.items()}


def answers(data, h):
    y = h[data['write']-1, data['receiver']]
    if not np.all(abs(y) == 1):
        raise ValueError('missing sign')
    return y > 0


class Likelihood:
    """Centre value, derivative and an upper bound valid throughout an interval."""

    def __init__(self, data, plus, arm, learned):
        low, high = ANGLES[arm]
        self.plus = plus
        self.age = data['age']
        if (self.age >= LAST).any() or np.any(data['poly'][:, LAST:] != 0):
            raise ValueError('unsupported age')
        self.low = np.arange(LAST)*low
        self.high = np.arange(LAST)*high
        self.a = np.ascontiguousarray(data['poly'][:, :LAST])
        self.b = data['high'].copy()
        terms = abs(self.a)
        bounds = [terms@(self.low**k)+abs(self.b)*self.high[self.age]**k for k in range(3)]
        self.half_second = bounds[1]**2+bounds[0]*bounds[2]
        p = abs(clock.amplitude(data, *learned))**2
        q = np.clip(p, 1.e-12, 1-1.e-12)
        self.reference = float(np.log(np.where(plus, q, 1-q)).sum())

    def at(self, r):
        lo = np.exp(-1j*r*self.low)
        hi = np.exp(-1j*r*self.high)
        amplitude = self.a@lo+self.b*hi[self.age]
        derivative = self.a@(-1j*self.low*lo)+self.b*(-1j*self.high*hi)[self.age]
        p = abs(amplitude)**2
        if not np.isfinite(p).all() or np.any(p > 1+1.e-9):
            raise ArithmeticError('invalid probability')
        dp = 2*(amplitude.conj()*derivative).real
        return np.where(self.plus, p, 1-p), np.where(self.plus, dp, -dp)

    def upper(self, centre, h):
        p, dp = self.at(centre)
        d = np.maximum(.0001, p)
        return float((np.log(d)+(p-d)/d).sum()+h*abs((dp/d).sum())
                     + h*h*(self.half_second/d).sum())

    def cover(self):
        intervals = []

        def visit(a, b):
            if self.reference-self.upper((a+b)/2, (b-a)/2) > LIMIT:
                return
            if b-a <= 1/1024:
                if intervals and intervals[-1][1] == a:
                    intervals[-1][1] = b
                else:
                    intervals.append([a, b])
                return
            visit(a, (a+b)/2)
            visit((a+b)/2, b)

        visit(0., 2.)
        return intervals

    def summary(self):
        if not len(self.plus):
            return dict(signs=0, cover=[[0., 2.]])
        p = self.at(1.)[0]
        if np.any(p <= 0):
            raise ArithmeticError('zero likelihood at declared setting')
        return dict(signs=len(p), reference=self.reference,
                    advantage=float(self.reference-np.log(p).sum()), cover=self.cover())


def report(sites, samples):
    learned = json.loads(REFERENCE.read_bytes())
    result = dict(calibration=booking.digest(REFERENCE))
    for name in sites:
        group = dict(homes=sites[name].tolist())
        data = np.concatenate([rows for rows, _ in samples[name]])
        for arm in ANGLES:
            plus = np.concatenate([y[arm] for _, y in samples[name]])
            ref = learned[arm]['constant']['angles']
            group[arm] = Likelihood(data, plus, arm, ref).summary()
        result[name] = group
    return result
