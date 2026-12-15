"""Infer a positive energy and a transverse speed from two occupations."""

from math import log, sin

import numpy as np

from ...read import Unresolved, intersects
from .. import Q, T
from . import ATTEMPTS, SCHEDULE


def contrasts(counts):
    a = np.asarray(counts)
    if a.shape != (len(SCHEDULE), 3) or a.dtype.kind not in "iu":
        raise ValueError("Malformed pulse records")
    if np.any(a < 0) or np.any(a > ATTEMPTS) or np.any(a.sum(axis=1) != ATTEMPTS):
        raise ValueError("Inconsistent attempts")
    accepted = ATTEMPTS-a[:, 0].astype(np.int64)
    if min(accepted) <= 0:
        raise Unresolved("No signed deliveries")
    value = 2*a[:, 2]/accepted-1
    error = np.sqrt(2*log(2*65536/.01)/accepted)+1e-12
    if value[0]-error[0] <= 1/(4*116):
        raise Unresolved("No reference signal")
    ratio = value[1:]/value[0]
    width = (error[1:]+abs(ratio)*error[0])/(value[0]-error[0])
    width += 2e-7
    return np.column_stack((ratio-width, ratio+width))


def weigh(first, second):
    if np.min([first, second]) <= 0:
        raise Unresolved("No resolved odd motion")
    cosine = (second/first[::-1])**.25/2
    if cosine[1] >= 1:
        raise Unresolved("Outside the short hold branch")
    e = np.arccos(cosine[::-1])/2
    y = first**.25*e/np.sin(2*e)
    if e[0] <= y[1]:
        raise Unresolved("No positive rest price")
    mass = np.sqrt(e**2-y[::-1]**2)
    held = (y*np.sin(3*e[::-1])/e[::-1])**4
    return dict(rest=mass, speed=y/(T*sin(Q)), single=held, double=held**2)


def infer(counts):
    first, second, xy, yz, same, reverse = contrasts(counts)
    result = weigh(first, second)
    single, double = result["single"], result["double"]
    result.update(taps=[xy, yz, same, reverse],
                  held=[bool(intersects(guess, data)) for guess, data in
                        ((single, xy), (single, yz), (double, same), (-double[::-1], reverse))],
                  order_change=bool(reverse[1] < 0 < same[0]),
                  opposite=bool(intersects(same, -reverse[::-1]) and same[0] > 0))
    return result
