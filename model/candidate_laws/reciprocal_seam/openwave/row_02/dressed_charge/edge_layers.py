"""Two disjoint exchange layers. Each commits one complete electric comparison."""

from fractions import Fraction as F
from functools import cache
import json
from math import factorial

import numpy as np

from . import charged_edge as edge, edge_clock as clock

SCALE = 10**11


@cache
def trig(x):
    """Degree 14, with error below 1/15! for each component."""
    if abs(x) > 1:
        raise ValueError("Outside Taylor range")
    return tuple(sum((-1)**(j//2)*x**j/factorial(j) for j in range(p, 15, 2)) for p in (1, 0))


@cache
def block(a, b, gain, angle):
    """Rounded diagonal, off-diagonal, diagonal of the two-seat Cayley block."""
    s, c = trig(F(gain, 6))
    u, v = trig(F(a+b, 72)+F(gain, 6)-angle)
    w, z = trig(F(a-b, 72))
    return tuple(round(SCALE*x/(v+c*z)) for x in (u+c*w, -s, u-c*w))


def count(v, gain, angle):
    """Exact negative count at the requested angle by two integer comparisons."""
    angle = F(angle)
    if gain not in (1, 2) or max(map(abs, v)) > 4 or abs(angle) > F(11, 250):
        raise ValueError("Outside the certified angles")
    diagonal = [0]*len(v)
    links = [0]
    for j, (a, b) in enumerate(zip(v, v[1:])):
        p, q, r = block(a, b, gain, angle)
        diagonal[j] += p
        diagonal[j+1] += r
        links.append(q*q)
    for j in (0, -1):
        s, c = trig((F(v[j], 36)-angle)/2)
        diagonal[j] += round(SCALE*s/c)

    def pivots(shift):
        prev, cur, neg = 0, 1, 0
        for d, squared in zip(diagonal, links, strict=True):
            prev, cur = cur, (d+shift)*cur-squared*prev
            if not cur:
                raise ArithmeticError("Zero leading minor")
            neg += (prev < 0) != (cur < 0)
        return neg

    lo = pivots(100)
    if lo != pivots(-100):
        raise ArithmeticError("Rounding could change the sign")
    return lo


def certificate(m, gain):
    """Smallest signed angle per comparison. All others exceed 0.044."""
    v = edge.costs(m)
    a, b = (-1500000, -1450000) if gain == 1 else (88000, 140000)
    if m == 11:
        a = -1473727 if gain == 1 else 88849
        b = a+1
    lo, hi = F(a, 10**8), F(b, 10**8)
    if [count(v, gain, t) for t in (lo, hi, F(11, 250))] != [0, 1, 1]:
        raise ArithmeticError("Unresolved line")
    return lo, hi


def period(m, gain=None):
    """Even then odd with c4 after each. Omit gain for full booked swaps."""
    phase = np.exp(-1j*np.array(edge.costs(m))/36)
    relative = -1 if gain is None else np.exp(-1j*gain/3)
    u = np.eye(len(phase))
    for parity in (0, 1):
        swap = np.arange(len(phase))
        left = swap[parity:-1:2].copy()
        swap[left], swap[left+1] = left+1, left
        u = phase[:, None]*((1+relative)*u+(1-relative)*u[swap])/2
    return u


def scores(gain):
    """Eight uniform waits of 0 through 63 periods and the scanned delay."""
    u = period(11, gain)
    mean, power = np.eye(len(u)), u
    for _ in range(6):
        mean = (mean+power@mean)/2
        power = power@power
    x = np.linalg.matrix_power(mean, 8)[:, 0]
    yield x[0]
    for _ in range(11):
        yield (u@x)[0]
        u = u@u


def run(gain):
    for m in range(1, 17):
        certificate(m, gain)
    data = clock.sample(scores(gain), 26612680+gain)
    return dict(period_counts=data, per_comparison=[x/2 for x in data["phase"]])


if __name__ == "__main__":
    print(json.dumps({j: run(j) for j in (1, 2)}, allow_nan=False))
