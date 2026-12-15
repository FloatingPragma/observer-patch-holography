"""Distinguish a shared field from two separate bills at the recovered ports."""

from itertools import product
from math import asin, atan2, hypot, sqrt

import numpy as np

from ..two_lane import counts, guide
from . import audit, frame, meter

WAIT = 4
INPUTS = tuple(product(range(2), repeat=2))


def recovered(filled, bank, released):
    case = meter.CASES[bank]
    rho = meter.exchange(filled, case)[:4, :4] if released else filled[0]
    u = frame.flight(audit.KICK, 3)
    v = frame.reversal() @ frame.flight(-audit.KICK, 3) @ frame.reversal()
    y = u @ rho @ u.conj().T
    z = v.conj().T @ frame.port(bank)
    p = float(np.vdot(z, y @ z).real)
    return 1-p if bank else p


def reading(p, q, field, shared, rng):
    """Retain misses. The switch compares the active tail to the same parked inputs."""
    z = 0j
    for i, j in INPUTS:
        weight = (p if i else 1-p)*(q if j else 1-q)
        a = i*frame.Q
        b = -j*frame.Q
        if shared:
            energy = (field+a+b)**2+field**2
        else:
            energy = (field+a)**2+(field+b)**2
        z += weight*np.exp(-1j*WAIT*energy/guide.PHASE_DENOMINATOR)
    return [counts.draw(rng, (1+v)/2) for v in (z.real, z.imag)]


def sample(filled, rng):
    p = [[recovered(filled, bank, active) for active in (False, True)] for bank in (0, 1)]
    return [dict(field=f, shared=shared, rates=[
        reading(p[0][i], p[1][j], f, shared, rng) for i, j in INPUTS])
        for f in (-1, -2, 0, -3) for shared in (False, True)]


def phase(pair):
    x, y = [2*counts.frequency(k)-1 for k in pair]
    radius = 2*sqrt(2)*counts.ERROR
    if hypot(x, y) <= radius:
        raise ValueError("Unresolved field visibility")
    return atan2(y, x), asin(radius/hypot(x, y))


def mixed(rates):
    raw = [phase(row) for row in rates]
    z = sum(sign*angle for sign, (angle, _) in zip((1, -1, -1, 1), raw, strict=True))
    a = float(np.angle(np.exp(1j*z)))
    error = sum(width for _, width in raw)
    if abs(a)+error >= np.pi:
        raise ValueError("Unresolved mixed phase branch")
    return counts.ratio([a-error, a+error], [18*WAIT]*2)
