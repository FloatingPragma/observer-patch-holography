"""Bounds from a stopped load journal. No oscillator, link model or optical clock."""
from math import comb
from typing import NamedTuple

import numpy as np

from ..chime import sphere


class Counts(NamedTuple):
    homes: int
    excess: int
    pairs: int
    writes: int


def inventory(log):
    """Use a delivered journal. The inbox has already checked both ends and settlement."""
    start = np.asarray(log['initial_loads'], dtype=int)
    n, t = len(start), int(log['passes'])
    if t < 1:
        raise ValueError('need an active load history')
    words = sphere._codes(log).reshape(n, t, 3)
    i, slot = np.nonzero(np.asarray(log['partners']) > np.arange(n)[:, None])
    codes = words[i, :, slot]
    before = codes//9
    # In base three the incoming pairs 02, 20 and 11 are 2, 6 and 4.
    contacts = np.column_stack([(before == code).sum(axis=1) for code in (2, 6, 4)])
    q = int((start-1).sum())
    k = (int(np.count_nonzero(start-1))-abs(q))//2
    if k < 1 or contacts[:, :2].sum() != k:
        raise ValueError('different pair count')
    if np.any((codes % 9 != 4) & ((before == 2) | (before == 4) | (before == 6))):
        raise ValueError('non-single output at total two')
    return Counts(n, q, k, t), contacts


def populations(counts, ratio):
    """Exact integer weights for the number j of removable pairs at fixed net load."""
    n, q, k, t = counts
    q = abs(q)
    m = (n-q)//2
    if not isinstance(ratio, int) or ratio < 1 or not 1 <= k <= m or t < 1:
        raise ValueError('invalid active sector or ratio')
    w = comb(n, q)*ratio**m
    zero = w
    active = tail = 0
    for j in range(1, m+1):
        left = n-q-2*(j-1)
        w, rem = divmod(w*left*(left-1), ratio*j*(j+q))
        if rem:
            raise ArithmeticError('nonintegral census weight')
        active += w
        if j >= k:
            tail += w
    return zero, active, tail


def split(counts):
    """Any positive integer split works. Bracket the crossing of the two tail bounds."""
    def difference(r):
        zero, _, tail = populations(counts, r)
        return counts.writes*zero-tail
    a, b = 1, counts.homes**2
    while b-a > 1:
        mid = (a+b)//2
        if difference(mid) < 0:
            a = mid
        else:
            b = mid
    options = []
    for r in (a, b):
        zero, active, tail = populations(counts, r)
        num = 2*max(counts.writes*zero, tail)
        options.append((r, min(num, active), active))
    (_, u, v), (_, x, y) = options
    return options[int(u*y > x*v)]


def upper(num, den):
    """A four-significant-digit upper bound even below the floating point floor."""
    if den <= 0:
        raise ValueError('need a positive denominator')
    if num >= den:
        return '1'
    if num <= 0:
        raise ValueError('need a positive numerator')
    exponent = 0
    while num < den:
        num *= 10
        exponent += 1
    digits = (1000*num+den-1)//den
    if digits == 10000:
        digits, exponent = 1000, exponent-1
    return f'{digits//1000}.{digits%1000:03d}e-{exponent}'


def contact_bound(contacts, ratio):
    """Lower log scores in millionths. Allow arbitrary fixed seam kernels."""
    if not isinstance(ratio, int) or ratio < 1:
        raise ValueError('need a positive integer price ratio')
    n, m, h = contacts.T
    sides = (n > 0).astype(int)+(m > 0)
    # Lower bound on min_{0<u<=1} -log(u)+hu/R. Round the linear part once.
    def lower(weight):
        small = h <= ratio
        large = h[~small]
        term = (3*large-ratio)*10**6//(large+ratio)
        return int(h[small] @ weight[small])*10**6//ratio + int(term @ weight[~small])
    return lower(sides), lower(2*(sides == 2))


def exposure(contacts):
    """Singles facing an observed loss direction on that same seam."""
    n, m, h = contacts.T
    sides = (n > 0).astype(int)+(m > 0)
    directed, paired = int(h @ sides), int(2*h[sides == 2].sum())
    scores = contact_bound(contacts, 25)

    def rejected(k):
        lo, hi = 0, directed//7+1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if contact_bound(contacts, mid)[k] >= 7*10**6:
                lo = mid
            else:
                hi = mid
        return lo
    return dict(losses=[int(n.sum()), int(m.sum())], holds=int(h.sum()),
                directed=directed, paired=paired, score25=[s/1.e6 for s in scores],
                rejected_through=[rejected(0), rejected(1)])


def assess(log):
    counts, contacts = inventory(log)
    r, num, den = split(counts)
    z, a, _ = populations(counts, 25)
    return dict(**counts._asdict(), split=r, stationary=upper(num, den),
                prepared=upper(counts.writes*z, a), **exposure(contacts))
