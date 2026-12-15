"""Recover a band of at most ten positive lines using measured local overlaps."""

from math import asin, pi, sqrt

import numpy as np
from scipy.linalg import eig, eigh

from ..two_lane import counts

WIDTH = 128
DELAY = 256
LINES = 10
RADIUS = WIDTH*2*sqrt(2)*counts.ERROR


def moments(hits):
    if len(hits) != DELAY+WIDTH:
        raise ValueError("Incomplete delay family")
    z = []
    for row in hits:
        a, b, x, y = map(counts.frequency, row)
        z.append(complex(a-b, x-y))
    if abs(z[0].imag) > 2*counts.ERROR:
        raise ValueError("Nonreal starting overlap")
    z[0] = z[0].real
    sequence = np.array([*np.conjugate(z[:0:-1]), *z])
    d = np.arange(WIDTH)
    index = len(z)-1+d[:, None]-d
    return tuple(sequence[index+t] for t in (0, 1, DELAY))


def branch(root, radius):
    if abs(root) <= radius or abs(abs(root)-1) > radius:
        raise ValueError("Unresolved unit phase")
    return -float(np.angle(root)), asin(radius/abs(root))


def isolate(early, later):
    a, r = early
    b, s = later
    n = round((DELAY*a-b)/(2*pi))
    centre = (b+2*pi*n)/DELAY
    width = s/DELAY
    if not (0 < a-r and a+r < pi and abs(centre-a) <= r+width
            and abs(centre-a)+r+width < 2*pi/DELAY):
        raise ValueError("Ambiguous delay branch")
    return [max(a-r, centre-width), min(a+r, centre+width)]


def solve(hits):
    t, u, v = moments(hits)
    values, basis = eigh(t)
    if values[0] < -RADIUS or values[-LINES-1] > RADIUS:
        raise ValueError("Incompatible with ten positive lines")
    q = basis[:, -LINES:]
    b, a, late = (q.conj().T @ x @ q for x in (t, u, v))
    floor = float(np.linalg.eigvalsh(b)[0])-RADIUS
    if floor <= 0:
        raise ValueError("Fewer than ten resolved modes")
    roots, modes = eig(a, b)
    radii = []
    for z, x in zip(roots, modes.T, strict=True):
        norm = np.vdot(x, b @ x).real-RADIUS
        residual = np.linalg.norm((a-z*b) @ x)+RADIUS*(1+abs(z))
        radii.append(float(residual/sqrt(floor*norm)))
    out = []
    for i, (z, x, radius) in enumerate(zip(roots, modes.T, radii, strict=True)):
        sep = min(abs(z-w)-radii[j] for j, w in enumerate(roots) if i != j)
        if sep <= radius:
            raise ValueError("Overlapping frequency discs")
        base = np.vdot(x, b @ x).real
        long = np.vdot(x, late @ x)/base
        error = 2*RADIUS/base+2*(radius/sep)**2
        out.append(isolate(branch(z, radius), branch(long, error)))
    order = sorted(out)
    if any(x[1] >= y[0] for x, y in zip(order, order[1:])):
        raise ValueError("Tied frequencies")
    return order
