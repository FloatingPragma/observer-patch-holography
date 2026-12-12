"""An early/late sharp charging meter using only scores at named record delays."""

from functools import cache
import json
from math import asin, log, pi, sqrt

import mpmath as mp
from mpmath.matrices.eigen_symmetric import tridiag_eigen
import numpy as np

from . import charged_edge as edge
from .clock_barrier import below

WIDTH = 4096
MAX_POWER = 110
SHOTS = 2**22
SEED = 26612685
SCORES = 16*2*(MAX_POWER+2)
ERROR = sqrt(2*log(2*SCORES/.01)/SHOTS)
# A non-ground line has phase >= 1/36, < 1. Two uniform random waits.
RADIUS = sqrt(2)*ERROR+(73/WIDTH)**2


def controls(m):
    """Test support, gain and the resolution needed to distinguish nearby gains."""
    for array, gain, floor in ((edge.perturbed(m), 1, 29), (edge.jacobi(m, 2), 2, 13)):
        if below(array.diagonal().tolist(), 36*floor, 1000, gain):
            raise ArithmeticError("The displaced control no longer clears its bound")
    if m == 11:
        # Clear the denominator so these differences survive floating-point rounding.
        q = 2**68
        v = edge.costs(m)
        for error, ceiling, expected in ((-1, 0, 1), (1, 1, 0)):
            gain = q+error
            d = [q*t+6*gain*(1+(0 < j < len(v)-1)) for j, t in enumerate(v)]
            if below(d, 36*q*ceiling, 10**22, gain) != expected:
                raise ArithmeticError("Wrong gain sensitivity")


def entrance(electric):
    """All return lines for the one-lower release, at caller's precision."""
    diagonal = [int(x)+6*(1+(0 < i < len(electric)-1)) for i, x in enumerate(electric)]
    if below(diagonal, 1, 1) != 1 or max(map(abs, diagonal))+12 >= 36:
        raise ArithmeticError("The rejection bound needs a different pass band")
    n = len(diagonal)
    d = list(map(mp.mpf, diagonal))
    e = [mp.mpf(-6)]*(n-1)+[mp.mpf(0)]
    z = mp.zeros(1, n)
    z[0, 0] = 1
    tridiag_eigen(mp.mp, d, e, z)
    return tuple((v/36, w*w) for v, w in zip(d, z, strict=True))


def averages(lines):
    """Return scores for two uniform waits followed by a variable delay."""
    terms, step = [], []
    for t, weight in lines:
        amp = weight*(mp.sin(WIDTH*t/2)/(WIDTH*mp.sin(t/2)))**2
        terms.append(amp*mp.exp(-1j*(WIDTH-1)*t))
        step.append(mp.exp(-1j*t))
    # Double in high precision, downcast only the resulting scores.
    yield complex(sum(terms))
    for _ in range(MAX_POWER+1):
        yield complex(sum(a*b for a, b in zip(terms, step, strict=True)))
        step = [x*x for x in step]


@cache
def spectrum(m):
    """Numerical record simulator only. Inversion never receives this table."""
    with mp.workdps(80):
        return tuple(averages(entrance(edge.costs(m))))


def infer(samples):
    """The first resolved phase excursion determines when to end the schedule."""
    if (samples.ndim != 2 or samples.shape[1] != 2 or not 2 <= len(samples) <= MAX_POWER+2
            or not np.issubdtype(samples.dtype, np.integer)
            or np.any(samples < 0) or np.any(samples > SHOTS)):
        raise ValueError("Incomplete quadrature records")
    x, y = (2*samples/SHOTS-1).T
    z = x+1j*y
    if np.min(abs(z)) <= RADIUS:
        raise ValueError("Insufficient visibility")
    angle = -np.angle(z[1:]*z[0].conjugate())
    delta = 2*asin(RADIUS/np.min(abs(z)))
    if 2*1.1+3*delta >= pi:
        raise ValueError("The next delay could alias")
    lo, hi = -1., 1.
    for j, a in enumerate(angle):
        n = 1 << j
        lo, hi = max(lo, (a-delta)/n), min(hi, (a+delta)/n)
        if lo > hi:
            raise ValueError("Incompatible phase counts")
        if abs(a) >= 1.1:
            if j+1 != len(angle):
                raise ValueError("Continue only to the first resolved excursion")
            return float(lo), float(hi)
    raise ValueError("Horizon reached with no resolved excursion")


def sample(scores, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for z in scores:
        rows.append(rng.binomial(SHOTS, (1+np.array([z.real, z.imag]))/2))
        u = 2*rows[0]/SHOTS-1
        v = 2*rows[-1]/SHOTS-1
        if abs(np.angle(complex(*v)*complex(*u).conjugate())) >= 1.1:
            break
    data = np.array(rows)
    return dict(phase=infer(data), delay=1 << (len(data)-2), positive=data.tolist())


def simulate(m):
    controls(m)
    return sample(spectrum(m), SEED+m)


if __name__ == "__main__":
    print(json.dumps({4*m+1: simulate(m) for m in range(1, 17)}, allow_nan=False))
