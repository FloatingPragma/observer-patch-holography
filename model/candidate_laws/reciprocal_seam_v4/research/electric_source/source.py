"""Neutral creation between two charged contacts and a two-link colour supply."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ..pair_conversion import contact

LINKS = (1, 2)
REVERSED = (-1, -2)
ARMS = ((0, 0), (0, 1), (1, 0), (1, 1))


def channels(links):
    """Keep the original pump amplitudes only for a nonzero, cost-free write."""
    x, y = links
    return tuple(int(i) for i, q in zip(contact.BASIS[1:], contact.Q[1:], strict=True)
                 if q and (x+q)**2+(y+q)**2 == x*x+y*y)


def supply(n):
    """One colour at the first or the last holder. Read the actual electric drop."""
    if type(n) is not int or n % 2:
        raise ValueError("The two-link battery needs an even setting")
    a = (n//2+1)//2
    b = n//2+1-a
    s = Sector([(0, 1), (1, 2)], {0: 1, 1: 0, 2: 0}, (a, b))
    j = s.swaps[1, s.swaps[0, 0]]
    if s.words[j] != (0, 0, 1) or s.fluxes[j] != (a-1, b-1):
        raise ValueError("Colour or link missing at discharge")
    return s.fluxes[0], s.fluxes[j]


def square(fields):
    return sum(int(z)**2 for z in fields)


def charge(i):
    return int(contact.Q[contact.BASIS.index(i)])


def fields(i, arms, links, ends):
    """Tail links point out from each home. The two middle links point right."""
    l, r = arms
    x, y = links
    a, b = ends
    q = charge(i)
    return a-l*q, x+q, y+q, b+r*q


def check(i, arms, links, ends):
    a, x, y, b = fields(i, arms, links, ends)
    l, r = arms
    q = charge(i)
    stocks = np.array([l*q, (1-l)*q, 0, -(1-r)*q, -r*q])
    exterior = stocks-np.array([-a, a+x, y-x, b-y, -b])
    f, g = links
    c, d = ends
    if tuple(exterior) != (c, -c-f, f-g, g-d, d):
        raise ValueError("Inconsistent terminal charge and electric copies")
    return (a, x, y, b)


def words():
    return ((0, 0, 0),)+tuple((i, *arm) for i, arm in product(contact.BASIS[1:], ARMS))


def operator(n, links, ends, active, *, even=0., odd=0., drift=0., unguarded=False):
    """All ten source branches. The first column holds the unspent battery."""
    high, low = supply(n)
    v = words()
    start = check(0, (0, 0), links, ends)
    base = square(start)+square(low)
    power = (square(high)-square(low))/PHASE_DENOMINATOR
    h = np.zeros((len(v),)*2)
    h[0, 0] = power
    for j, (i, l, r) in enumerate(v[1:], 1):
        bill = square(check(i, (l, r), links, ends))+square(low)-base
        fees = [even+odd*charge(stock) for stock in (i, -i)]
        h[j, j] = bill/PHASE_DENOMINATOR+sum(fees)
        if l == r == 0 and (unguarded or i in channels(links)):
            h[j, 0] = h[0, j] = RATE*contact.CONVERT[0, contact.BASIS.index(i)]
        for side, on in enumerate(active):
            if on:
                k = v.index((i, 1-l, r) if side == 0 else (i, l, 1-r))
                h[j, j] += RATE
                h[j, k] -= RATE
        if l and r:
            h[j, j] += drift
    return h


def evolve(n, t, links, ends, active, **settings):
    """Exact invariant support of the launch, expanded onto the complete alphabet."""
    h = operator(n, links, ends, active, **settings)
    keep = {0}
    while True:
        other = keep.union(*[set(np.flatnonzero(h[j])) for j in keep])
        if other == keep:
            break
        keep = other
    idx = sorted(keep)
    x = np.zeros(len(h), complex)
    x[idx] = expm(-1j*t*h[np.ix_(idx, idx)])[:, 0]
    return x
