"""An open vacancy exit, a unique surviving line and finite no-click bounds."""

from functools import cache
import json
from math import factorial

import numpy as np

from . import frame_arms as arms

R = np.array([1, 0, -1, 0, 1, 0, -1, 0, 1, 0], dtype=np.int64)
NEUTRAL = np.array([1, 0, -1, -1, 0, 1, 1, 0, -1, 0], dtype=np.int64)
EDGES = tuple(zip(range(8), range(1, 9)))+((1, 9),)
POWER = 13
CHECKS = 2**POWER


def exits():
    return tuple(b[1][0] for _, b, _ in arms.copies())


@cache
def donors():
    word, _ = arms.blank()
    outside = word.keys()-set(sum(arms.support(), ()))-{3010}
    return tuple(sorted(i for i in outside if word[i] == 0)[:arms.SIZE])


@cache
def blank():
    """Make all exits vacant before moving any lower out of storage."""
    word, f = (a.copy() for a in arms.blank())
    for i, j in zip(exits(), donors(), strict=True):
        if (word[i], word[j]) != (4, 0):
            raise ValueError("Missing neutral exchange")
        for a, b in arms.source.transpose(arms.route(f, i, j)):
            arms.book(word, f, a, b)
    expected, old = arms.blank()
    if word != {**expected, **dict.fromkeys(exits(), 0), **dict.fromkeys(donors(), 4)} or f != old:
        raise ValueError("A controller changed the release field or the other stocks")
    return word, f


@cache
def field(k):
    """Measure costs by moving the stored lower on each edge of this open tree."""
    p, b, d = arms.copies()[k]
    sites = p+(b[1][0],)
    word, f = (a.copy() for a in blank())
    delta = [arms.book(word, f, d[0], p[0])]
    for i, j in EDGES:
        cost = arms.book(word, f, sites[i], sites[j])
        delta.append(delta[i]+cost)
        if word[sites[j]] != 5 or sum(t*t for t in f.values()) != arms.standing()+delta[-1]:
            raise ValueError("Wrong lower or signed work")
        if j == 8:
            for t in range(8, 1, -1):
                arms.book(word, f, sites[t], sites[t-1])
    return tuple(delta)


def numerator(k, gain):
    left, right = np.array(EDGES).T
    unit = np.eye(10, dtype=np.int64)
    diff = unit[left]-unit[right]
    return np.diag(field(k))+18*gain*(diff.T@diff)


def hamiltonian(k=0, gain=1):
    """Stationary generator in the one-active sector above the parked apparatus."""
    return numerator(k, gain)/36


def neutral(k):
    """Keep the lower in its store. Trade the upper at d2 for the entrance vacancy."""
    p, b, d = arms.copies()[k]
    sites = p+(b[1][0],)
    word, f = (a.copy() for a in blank())
    for edge in arms.source.transpose((d[1], d[0], p[0])):
        arms.book(word, f, *edge)
    if f != blank()[1] or (word[p[0]], word[d[0]], word[d[1]]) != (4, 5, 0):
        raise ValueError("Unmatched neutral transfer")
    for i, j in EDGES:
        if arms.book(word, f, sites[i], sites[j]) or word[sites[j]] != 4:
            raise ValueError("Unexpected neutral field change")
        if j == 8:
            for t in range(8, 1, -1):
                arms.book(word, f, sites[t], sites[t-1])
    return numerator(k, 1)-np.diag(field(k))


def rounded(a, divisor):
    return (a+divisor//2)//divisor


def skew_series(x, divisor, scale, degree=96):
    """Exact realified Taylor numerator and denominator for exp(-i x/divisor)."""
    if not np.issubdtype(x.dtype, np.integer) or not np.array_equal(x, x.T):
        raise ValueError("Expected a symmetric integer numerator")
    x = x.astype(object)
    radius = max(abs(x).sum(axis=1))
    if scale*radius**(degree+1) >= divisor**(degree+1)*factorial(degree+1):
        raise ValueError("Taylor remainder too large")
    z = np.zeros_like(x)
    a = np.block([[z, x], [-x, z]])
    unit = np.eye(len(a), dtype=int).astype(object)
    series, denominator = unit, 1
    for n in range(degree, 0, -1):
        denominator *= n*divisor
        series = unit*denominator+a@series
    return series, denominator


def integer_bound(gain):
    """A rigorous Frobenius upper bound on the iterated bright amplitude.

    Realify exp(-2iH), remove the known dark projector, then square with
    integer rounding. All scaling and norm tests here use Python integers.
    """
    if gain not in (1, 2):
        raise ValueError("Only the two calibrated releases are bounded")
    x = numerator(0, int(gain))
    dark = np.zeros_like(x)
    if gain == 1:
        np.testing.assert_array_equal(x@R, 9*R)
        dark = np.outer(R, R)
    if max(abs(x).sum(axis=1)) > 11*18:
        raise ValueError("The exponential bound needs a larger radius")
    z = np.zeros_like(x)
    # P = I - |exit><exit| - |r><r|, omitting r at gain two.
    q = np.diag([5]*9+[0])-dark
    projector = np.block([[q, z], [z, q]]).astype(object)
    scale = 2**100
    series, denominator = skew_series(x, 18, scale)
    value = rounded(scale*(projector@series@projector), 25*denominator)
    error = 21
    for _ in range(POWER):
        if error >= scale:
            raise ArithmeticError("Lost contractivity in the bound")
        value = rounded(value@value, scale)
        error = 3*error+20
    # Operator norm <= Frobenius norm. Certify even the weaker gain-two case.
    factor = 10**(18 if gain == 1 else 12)
    if factor*error >= scale or sum((value*value).flat)*factor**2 >= (scale-factor*error)**2:
        raise ArithmeticError("Bright return unresolved")
    return factor


def response():
    for k in range(arms.SIZE):
        np.testing.assert_array_equal(field(k), [-9, -30, -27, -30, -27, -30, -27, -30, -9, -45])
        np.testing.assert_array_equal(neutral(k)@NEUTRAL, 18*NEUTRAL)
    out = {}
    for gain in (1, 2):
        h = hamiltonian(gain=gain)
        energy, modes = np.linalg.eigh(h)
        out[gain] = dict(energies=energy.tolist(), exit_weights=(modes[9]**2).tolist(),
                         residual_amplitude_denominator=integer_bound(gain))
    return dict(entrances=[p[0] for p in arms.support()], exits=exits(), donors=donors(),
                checks=CHECKS, comparisons=6*CHECKS, lines=out,
                neutral_word=NEUTRAL.tolist(), neutral_weight=1/int(NEUTRAL@NEUTRAL))


if __name__ == "__main__":
    print(json.dumps(response(), allow_nan=False))
