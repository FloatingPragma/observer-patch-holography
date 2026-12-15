"""Infer a B tip price without its wiring or readings. Freeze before the local B test."""

from fractions import Fraction
from math import inf, log, nextafter, sqrt

import numpy as np

from ..native_pairs.clocks import WAITS
from . import kinetic, kinetic_plan

SETTINGS = tuple((f, mask, other) for f, mask in ((0, 0), (-1, 0), (0, 5))
                 for other in (1, 2, 3))+((0, 2, 1), (-1, 2, 3))
SEED = 1091
LOCAL_SEED = 1093
TRIALS = kinetic_plan.TRIALS
ERROR = sqrt(log(2*len(WAITS)*len(SETTINGS)*2*4/.01)/(2*TRIALS))+1e-7


class Box:
    """Rational interval arithmetic on the binary inputs, rounded outwards at output."""

    def __init__(self, lower, upper):
        self.lo, self.hi = Fraction(lower), Fraction(upper)
        if self.lo > self.hi:
            raise ValueError("Reversed input interval")

    def __add__(self, other):
        return Box(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return Box(self.lo-other.hi, self.hi-other.lo)

    def __mul__(self, other):
        p = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Box(min(p), max(p))

    def __truediv__(self, other):
        if other.lo <= 0 <= other.hi:
            raise ValueError("The observations leave the inverse singular")
        return self*Box(1/other.hi, 1/other.lo)

    def bounds(self):
        return nextafter(float(self.lo), -inf), nextafter(float(self.hi), inf)


def infer(static, moving, gain, impulse):
    m, e, g, k = (Box(*x) for x in (static, moving, gain, impulse))
    a = m*(g+g-m)/(g-m)
    high = g+g+a-m
    p = (e-m)*(e+m)-k*k
    cofactor = (e-m)*(m*m-g*g-g*g)+p*(e-g-a)
    b = a-p*(e*e-k*k-high*high)/cofactor
    return dict(local=a.bounds(), remote=b.bounds(), cofactor=cofactor.bounds())


def forecast(gain, impulse):
    rng = np.random.default_rng(SEED)
    rows = []
    for trial, (f, mask, other) in enumerate(SETTINGS):
        hits = [rng.binomial(TRIALS, kinetic.rates(f, mask, hand, other)) for hand in (1, -1)]
        m = kinetic.read(hits[0], 1e-9, ERROR)
        e = kinetic.read(hits[1], (.0007/.012)**2+1e-9, ERROR)
        rows.append(dict(trial=trial, hits=[a.tolist() for a in hits], static=m, moving=e,
                         **infer(m, e, gain, impulse)))
    return dict(seed=SEED, trials=TRIALS, error=ERROR, rows=rows)
