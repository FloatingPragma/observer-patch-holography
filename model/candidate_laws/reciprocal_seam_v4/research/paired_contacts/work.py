"""One-charge work with either parking site. Pairing those sites removes their bias."""

from math import asin, log1p, sqrt

import numpy as np

from ..contact_order.work import interval
from ..internal_charge.balance import clock


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(x, a):
    return tuple(sorted((a*x[0], a*x[1])))


def product(x, y):
    a = [i*j for i in x for j in y]
    return min(a), max(a)


def divide(x, y):
    if y[0] <= 0:
        raise ValueError("Unresolved occupation change")
    return product(x, (1/y[1], 1/y[0]))


def read(rows, hole, *, bias=None):
    """Use clock plus seven binary intervals per parking site, far then near."""
    p = np.asarray(rows)
    if (p.shape != (2, 8, 2) or not np.all((0 <= p) & (p <= 1))
            or np.any(p[:, :, 0] > p[:, :, 1])):
        raise ValueError("Invalid clock and occupation flags")
    numer, denom = (0., 0.), (0., 0.)
    singles = []
    for j, (timing, fine, t, r, plus, minus, vacancy, outside) in enumerate(p):
        if max(vacancy[1], outside[1]) >= 1:
            raise ValueError("Unresolved spectator count")
        g = tuple(asin(sqrt(x)) for x in timing)
        defect = -log1p(-vacancy[1])-log1p(-outside[1])
        switch = scale(add(minus, scale(plus, -1)), 1/256)
        price = divide(add(switch, (-8*defect, 0.)), t)
        sign = (1-2*int(hole))*(2*j-1)
        pay = product(g, add(price, scale(fine, 4*sign)))
        weight = divide(r, t)
        numer, denom = add(numer, pay), add(denom, weight)
        if bias is not None:
            singles.append(divide(add(pay, (-sign*bias, -sign*bias)), weight))
    return dict(paired=divide(numer, denom), singles=singles)


def measure(contact, *, trials=20_000_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid sampling plan")
    rng = np.random.default_rng(seed)
    scans = [contact.scan(j, trials, rng) for j in range(2)]
    # Draw fresh flags conditional on the two selected settings.
    budget = risk/16
    flags, records, samples = [], [], []
    guard = 1e-10
    for run in scans:
        peak = run["peak"]
        p = np.array([clock()[1][0], *peak["flags"]])
        if np.min(p) < -guard or np.max(p) > 1+guard:
            raise ValueError("Invalid binary flags")
        k = rng.binomial(trials, np.clip(p, 0., 1.))
        flags.append(np.clip(np.column_stack([p-guard, p+guard]), 0, 1))
        samples.append([interval(h, trials, budget) for h in k])
        records.append(dict(hits=k.tolist(), tick=peak["tick"]))
    bias = (contact.s.stores[0]-contact.s.stores[1])/2
    if np.max(abs(contact.s.fields-contact.s.stores)) > 1e-10:
        raise ValueError("Need equal guide and parking bills")
    return dict(scans=scans, records=records, seed=seed, risk=risk, trials=trials,
                ideal=read(flags, contact.hole, bias=bias),
                sampled=read(samples, contact.hole, bias=bias))
