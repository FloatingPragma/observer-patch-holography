"""A finite classical counter and a one-neighbour propagation limit."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..unison.round_screen import law
from . import lift, reserve, spectrum
from .law import busy, settle

FRESH = [(l,s+100) for l,s in reserve.FRESH]


def capacity(c):
    return int(np.ceil(c.radius/(law.H*np.sqrt(1.5))))


def step(c, counts, bits):
    a,b = c.edges.T
    next_counts = counts+2*bits-1
    np.maximum.at(next_counts, a, counts[b]-1)
    np.maximum.at(next_counts, b, counts[a]-1)
    return np.clip(next_counts, 0, capacity(c))


class Counter(reserve.Reserve):
    def open(self, log, edges=None):
        result = super().open(log, edges)
        if edges is not None:
            self.counts = np.zeros_like(self.bits)
        return result

    def commit_rate(self, rate):
        self.bits = busy(rate)
        if self.enabled:
            self.counts = step(self.chart, self.counts, self.bits)
            self.d = 1-self.counts/(2*capacity(self.chart))


def replay(c, rate):
    # Direct neighbourhood scan, independent of indexed maxima in the kernel.
    neighbours = [[] for _ in c.area]
    for i,j in c.edges:
        neighbours[i].append(j)
        neighbours[j].append(i)
    cap = capacity(c)
    f = np.zeros(rate.shape, dtype=np.int32)
    for t, previous in enumerate(rate[:-1]):
        choices = f[t]+2*busy(previous)-1
        for i, group in enumerate(neighbours):
            f[t+1, i] = min(cap, max(0, int(choices[i]), int(f[t, group].max())-1))
    return 1-f/(2*cap)


def check(c, d):
    cap = capacity(c)
    a,b = c.edges.T
    pin = 1.5/(4*c.radius**2)
    deg = np.bincount(c.edges.ravel(), weights=np.repeat(c.weight, 2))/c.area
    lower = pin/2-deg.max()/(16*cap**2)
    upper = law.H**2*(2*deg.max()+pin+deg.max()/(4*cap))
    jump = float(np.abs(d[:,a]-d[:,b]).max())
    if (lower<=0 or upper>=4 or jump>1/cap+1e-12 or d.min()<.5 or d.max()>1):
        raise ArithmeticError("outside certified range")
    return dict(cap=cap, frozen_lower=float(lower), max_step_bound=float(upper),
                max_jump=jump, held_saturation=float((d[len(d)//2:]==.5).mean()),
                held_spread=float(np.std(d[len(d)//2:], axis=1).mean()))


def run(root):
    data = reserve.run(root, bookings=FRESH, decode=replay, verify=check)
    dipole = [lift.audit(root, t, decode=replay) for t in data['trials']]
    waves = spectrum.report(root, records=data['trials'], decode=replay)
    return dict(**data, dipole=dipole, waves=waves)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    ap.add_argument('--generate', action='store_true')
    args = ap.parse_args()
    if args.generate:
        for level, seed in FRESH:
            settle(level, seed, True, args.root, cls=Counter)
    result = run(args.root)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['held'])
