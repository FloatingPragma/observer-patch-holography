"""Integrate positive frequency windows directly against the local detector counts."""

from math import cos, pi, sin

import numpy as np

from ..two_lane import counts


def kernel(length, power):
    """Coefficients of the centred power of a box average, for even power."""
    result = np.ones(1)
    for _ in range(power):
        result = np.convolve(result, np.ones(length)/length)
    return result


def integrate(hits, coefficients):
    """Estimate a real trigonometric polynomial from nonnegative delays."""
    n = len(coefficients)//2
    if n >= len(hits) or not np.allclose(coefficients, coefficients[::-1].conj(), atol=1e-14, rtol=0):
        raise ValueError("Missing moments or asymmetric window")
    a, b, x, y = np.array([[counts.frequency(k) for k in row] for row in hits[:n+1]]).T
    w = coefficients[n:]
    factors = np.r_[1, 2*np.ones(n)]
    score = (w*(a-b+1j*(x-y))).real @ factors
    error = 2*counts.ERROR*(abs(w.real)+abs(w.imag)) @ factors
    return float(score-error), float(score+error)


def measure(hits, centre=.39270):
    """The centre was chosen after the local experiment. Allow arbitrary positive spectra."""
    short = kernel(64, 4)
    delays = np.arange(130, 258)
    loss = np.zeros(515)
    loss[257] = 1.
    loss[257+delays] = loss[257-delays] = -.5/len(delays)
    long = np.convolve(short, loss)
    a, b = integrate(hits, short*np.exp(1j*centre*np.arange(-126, 127)))
    _, d = integrate(hits, long*np.exp(1j*centre*np.arange(-383, 384)))
    radius = .001
    floor = min(sum(1-cos(t*radius) for t in delays)/len(delays),
                1-sin(64*pi/257)/(128*sin(pi/514)), .5)
    inside = (sin(32*radius)/(64*sin(radius/2)))**4
    near = [max(0., a-d/floor), b/inside]
    step = 2*pi/384
    grid = step*np.arange(22)
    low = kernel(128, 6)*np.exp(1j*np.outer(grid, np.arange(-381, 382))).sum(axis=0)
    _, cap = integrate(hits, low)
    below = cap/(sin(pi/6)/(128*sin(pi/768)))**6
    if d < 0 or near[0] > near[1] or below < 0:
        raise ValueError("Inconsistent positive spectrum")
    return dict(centre=centre, radius=radius, near=near, below_035=below)
