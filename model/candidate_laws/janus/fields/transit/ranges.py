"""Rational bounds for the minimax reconstruction. See RANGES.md for the proof."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path

import numpy as np

from . import incidence


def roots(low, high):
    """Enclose square roots of nonnegative rational arguments."""
    scale = 10**16
    assert 0 <= low <= high
    return (F(isqrt(int(low*scale**2)), scale),
            F(isqrt(int(high*scale**2))+1, scale))


def constants():
    q, Q = roots(F(5), F(5))
    c, C = roots((5+2*q)/15, (5+2*Q)/15)
    s, S = roots((10-2*Q)/15, (10-2*q)/15)
    a, A = roots(3*(3+q)/8, 3*(3+Q)/8)
    b, B = roots((5+q)/10, (5+Q)/10)
    r, R = F("2.8647200251"), F("2.8647200252")
    # Check the signs of f(t,sqrt(t^2-b^2))-1 at the two endpoints.
    assert 2*r*(r-c*roots(r*r-B*B, r*r-B*B)[0]-s*b) < 1
    assert 2*R*(R-C*roots(R*R-b*b, R*R-b*b)[1]-S*B) > 1
    z, Z = roots(r*r-B*B, R*R-b*b)
    assert z > C*R and r > C*Z+S*B and r > A
    return (q, Q), (c, C), (a, A), (r, R), (z-A*C, Z-a*c)


def verify(chart):
    if not __debug__:
        raise RuntimeError("Enable certificate checks")
    n = len(chart)
    e, owner, ring = incidence.contacts(chart)
    u, v, opposite = incidence.directions(e)
    face = owner @ e
    logs, other = incidence.antipodes(chart)
    assert np.array_equal(face @ opposite, face[other])
    assert np.array_equal(ring @ opposite, ring[other])
    (q, Q), (c, C), (a, A), (r, R), beta = constants()
    if n == 20:
        r, R = a, A
    length = len(logs[0])-1
    # Every point is a nonnegative linear combination of the twelve directions.
    # Bound each weight at 10^-9 precision, then enclose each dot product by
    # direct integer matrix multiplication. Use Python integers throughout.
    scale = 10**9
    low, high = [], []
    for faces, corner in zip(face, ring):
        x, y = (a, A) if corner.any() else (r, R)
        assert beta[0] > 0
        low.append([int(scale*(int(i)*x/(3*C)+int(j)*beta[0]))
                    for i, j in zip(faces, corner)])
        high.append([1+int(scale*(int(i)*y/(3*c)+int(j)*beta[1]))
                     for i, j in zip(faces, corner)])
    lo, hi = np.array(low, dtype=object), np.array(high, dtype=object)
    # Round entries of the direction Gram matrix upwards, including negatives.
    gram = np.array([[int(i)*scale + (int(scale/q)+1 if j>0 else
                                     -int(scale/Q) if j<0 else 0)
                      for i, j in zip(row, col)] for row, col in zip(u, v)], dtype=object)
    upper = hi @ np.maximum(gram, 0) @ hi.T + lo @ np.minimum(gram, 0) @ lo.T
    checked = 0
    for i, log in enumerate(logs):
        for d in range(2, length):
            for j in log[d]:
                # Edge lengths and antipodes are exact by construction.
                if i < j:
                    chord2 = 2*r*r-2*F(upper[i, j], scale**3)
                    assert chord2 > (2*R*d/length)**2
                    checked += 1
    assert checked == n*(n-1)//2 - 3*n//2 - n//2
    return checked, F(length, 2)/R, F(length, 2)/r


if __name__ == "__main__":
    for row in Path(__file__).with_name("results.jsonl").read_text().splitlines():
        chart = json.loads(row)["chart"]
        checked, lo, hi = verify(chart)
        print(len(chart), checked, float(lo), float(hi))
