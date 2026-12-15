"""Binary records and a simultaneous finite-count allowance."""

from math import asin, log, pi, sqrt

import numpy as np

from ...dynamics import Sector

TRIALS = 2**38
BUDGET = 65536
ERROR = sqrt(log(2*BUDGET/.01)/(2*TRIALS))+1e-10
LONG = 4095
FIELD = 32


def draw(rng, probability):
    if not -1e-12 <= probability <= 1+1e-12:
        raise ValueError("Invalid detector probability")
    return int(rng.binomial(TRIALS, np.clip(probability, 0., 1.)))


def frequency(k):
    if type(k) is not int or not 0 <= k <= TRIALS:
        raise ValueError("Invalid detector count")
    return k/TRIALS


def bounds(k):
    p = frequency(k)
    return max(0., p-ERROR), min(1., p+ERROR)


def calibrate(rng):
    tag = Sector([(0, 1)], {0: 1, 1: 2}, (0,))
    colour = Sector([(0, 1)], {0: 1, 1: 0}, (0,))
    shift = colour.electric[1]-colour.electric[0]
    return dict(tag=[draw(rng, abs(tag.evolve(t)[1])**2) for t in (1, LONG)],
                colour=draw(rng, (1+np.sin(FIELD*shift))/2))


def scales(tag, colour):
    coarse, fine = [[asin(sqrt(p)) for p in bounds(k)] for k in tag]
    j = round(LONG*sum(coarse)/(2*pi))
    if not (j-.5)*pi < LONG*coarse[0] < LONG*coarse[1] < j*pi:
        raise ValueError("Unresolved neutral phase")
    gain = [(j*pi-a)/LONG for a in reversed(fine)]
    unit = [asin(2*p-1)/FIELD for p in bounds(colour)]
    if not coarse[0] <= gain[0] <= gain[1] <= coarse[1] or unit[0] <= 0:
        raise ValueError("Inconsistent scale")
    return dict(gain=gain, unit=unit)


def ratio(num, denom):
    if denom[0] <= 0:
        raise ValueError("Unresolved reference")
    x = [v/w for v in num for w in denom]
    return [min(x), max(x)]


def difference(a, b):
    return [a[0]-b[1], a[1]-b[0]]


def overlap(*ranges):
    return max(r[0] for r in ranges) <= min(r[1] for r in ranges)
