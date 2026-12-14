"""One local schedule for the filled reference and the work of a common impulse."""

from collections import Counter
from itertools import product
from math import sqrt
from operator import index

import numpy as np

from ...dynamics import RATE

LENGTH = 2048


def patterns(shift=0):
    """Each corner supplies u and the signed sine components in the chosen triad."""
    for corners in product(range(4), repeat=3):
        corners = (*corners[:2], (corners[2]+shift) % 4)
        yield (sum((0, 1, 2, 1)[k] for k in corners),
               *[(0, 1, 0, -1)[k] for k in corners])


def prices():
    """Mass, directional flag and multiplicity from the two right senses."""
    for offset, count in ((-(1+sqrt(5))/4, 2), ((sqrt(5)-1)/4, 2), (-.25, 8), (1/6, 18)):
        for side in (-1, 1):
            yield RATE*(1+side*offset), True, count
    yield RATE, False, 60


def blocks():
    counts = Counter()
    for u, *s in patterns():
        for m, directed, n in prices():
            k = u*u+directed*sum(x*x for x in s)
            counts[m, k] += n
    return np.array([[m, RATE*sqrt(k)/3, n] for (m, k), n in counts.items()]).T


def turn(x):
    return x**3*(10-15*x+6*x*x)


def run(length=LENGTH):
    """Evolve without preparing an energy eigenbasis or choosing pitches separately."""
    if index(length) < 1:
        raise ValueError("A ramp needs a positive duration")
    m, b, n = blocks()
    x, y = np.zeros_like(m, complex), np.ones_like(m, complex)
    last = paid = supplied = 0.
    for j in range(length):
        level = turn((j+.5)/length)
        step = float(n @ (2*b*(x.conj()*y).real))*(level-last)
        last = level
        paid += step
        supplied += max(0., step)
        v = b*level
        w = np.hypot(m, v)
        s, c = -1j*np.sin(w)/w, np.cos(w)
        x, y = c*x+s*(m*x+v*y), c*y+s*(v*x-m*y)
    step = float(n @ (2*b*(x.conj()*y).real))*(1-last)
    paid += step
    supplied += max(0., step)
    e = np.hypot(m, b)
    miss = abs((e+m)*x+b*y)**2/(2*e*(e+m))
    residual = float(n @ (2*e*miss))
    before = -float(n @ m)
    after = -float(n @ e)+residual
    if abs(after-before-paid) > 1e-8:
        raise ValueError("A switch or wait lost energy")
    return dict(length=length, count=int(sum(n)), before=before, after=after,
                supplied=supplied, returned=supplied-paid, excess=residual,
                misses=float(n @ miss), sharp_misses=float(n @ ((1-m/e)/2)))


def cycle(count=4, hand=1):
    """Translate the complete filling by a quarter step, wait and undo the kick."""
    paid = gain = 0.
    for z, t in zip(patterns(), patterns(hand), strict=True):
        for m, odd, n in prices():
            components = 4 if odd else 1
            a = np.array([m, *(RATE*np.array(z[:components])/3)])
            b = np.array([m, *(RATE*np.array(t[:components])/3)])
            x, y = np.linalg.norm(a), np.linalg.norm(b)
            overlap = np.dot(a, b)/(x*y)
            paid += n*(x-y*overlap)
            gain += 2*n*x*(1-overlap**2)*np.sin(y*count)**2
    return dict(first=float(paid), undo=float(gain-paid), net=float(gain))
