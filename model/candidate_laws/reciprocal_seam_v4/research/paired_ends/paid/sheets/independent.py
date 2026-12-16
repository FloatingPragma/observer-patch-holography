"""Weigh from normalized spin responses without any colour or speed input."""

from math import hypot, sqrt

import numpy as np

from . import T, bench, reader

WORDS = ((0, -1, 0), (1, 0, 1))


def records(array, rng, side, change):
    return [bench.sample(rng, bench.work(array, word, side, change)[0]) for word in WORDS]


def amplitude(spin):
    """Enclose the ratio e/m on the positive branch."""
    lower = [0 if a <= 0 <= b else min(abs(a), abs(b)) for a, b in spin]
    upper = [max(abs(a), abs(b)) for a, b in spin]
    if hypot(*upper) >= 1:
        raise reader.Unresolved("No finite positive branch")
    return tuple(1/sqrt(1-hypot(*v)**2) for v in (lower, upper))


def weigh(data, side):
    """Eliminate the common fee with two unequal, moving energy ratios."""
    trials = reader.mean(data, (2, 9))
    (first, u, _), (second, v, _) = [reader.observe(side, row) for row in trials]
    a, b = amplitude(u), amplitude(v)
    pad = reader.DRIFT
    error = pad*(a[1]+b[1])
    if a[1] >= b[0] or first[1]+error >= second[0]:
        raise reader.Unresolved("Insufficient line contrast")
    lo = (second[0]-first[1]-error)/(b[1]-a[0])
    hi = (second[1]-first[0]+error)/(b[0]-a[1])
    if lo <= pad:
        raise reader.Unresolved("No resolved mass")
    local = (first[0]-hi*(a[1]-1)-pad*a[1], first[1]-lo*(a[0]-1)+pad*a[1])
    return dict(rest=(lo, hi), stationary=local, spin=v,
                energy=((lo-pad)*b[0], (hi+pad)*b[1]))


def speeds(result, frame):
    """Compare the second shot with the lateral and normal colour translations."""
    _, direction = reader.kinetic(frame, WORDS[1])
    out = []
    for j in (0, 2):
        scale = direction[j]
        if not 0 < scale <= T:
            raise reader.Unresolved("Unresolved translation")
        bounds = np.outer(result["spin"][j], result["energy"])/scale
        out.append((float(bounds.min()), float(bounds.max())))
    return out
