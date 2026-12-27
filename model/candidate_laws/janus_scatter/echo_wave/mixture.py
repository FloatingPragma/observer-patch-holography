"""Dual responses for unbounded mixtures of complete echo transfers."""
from fractions import Fraction
from math import log, sqrt

import numpy as np

from .analysis import D, G
from .detector import propagate


def _inverse(rows):
    n = len(rows)
    aug = [row + [Fraction(j == i) for j in range(n)] for i, row in enumerate(rows)]
    for i, row in enumerate(aug):
        pivot = row[i]
        if pivot <= 0:
            raise ValueError("Singular transfer Gram matrix")
        row[:] = [x/pivot for x in row]
        for j, other in enumerate(aug):
            if i != j:
                coeff = other[i]
                other[:] = [x-coeff*y for x, y in zip(other, row, strict=True)]
    return [row[n:] for row in aug]


def dual(edge):
    """Traces and elimination are rational. Powers fit signed 64 bits here."""
    m = len(edge)
    degree = {60: 8, 240: 12}[m]
    power = np.eye(m, dtype=np.int64)
    trace = []
    for k in range(degree+1):
        trace.append(Fraction(int(power.trace()), m*3**k))
        power = propagate(power, edge)
    gram = [[trace[abs(j-i)] for j in range(degree+1)] for i in range(degree+1)]
    return _inverse(gram)


def lower(samples, target, tail, v):
    """Grid inversion. Each proposal is a separate test, in increasing order."""
    if not np.size(samples) or not np.isfinite(samples).all():
        raise ValueError("Missing or nonfinite observations")
    if not 0 <= tail < target or v <= 0:
        raise ValueError("Insufficient separation")
    last = -1
    for i in range(1000):
        q = i/1000
        center = tail + q*(target-tail)
        var = v+q*(1-q)*(target-tail)**2
        a = sqrt(2*log(1000)/(len(samples)*var))
        z = np.maximum(-1., a*(samples-center))
        factor = np.log1p(z+z*z/2).sum()-len(samples)*log(1+a*a*var/2)
        if factor <= log(1000):
            break
        last = i
    return max(0, last)/1000


def limits(edge, x, answers):
    inv = dual(edge)
    n, m = x.shape
    if answers.shape != (n, m, 5) or m != len(edge):
        raise ValueError("Wrong detector panel")
    power = x.astype(np.int64)
    products = []
    for k in range(len(inv)):
        products.append(np.einsum("ni,nit->nt", power, answers)/(m*3**k))
        power = propagate(power, edge)
    rows = []
    for t in range(5):
        h = float(inv[t][t])
        y = sum(float(a)*p[:, t] for a, p in zip(inv[t], products, strict=True))
        target = D*G**t
        tail = D*G**len(inv)*sqrt(h)
        q = lower(y, target, tail, 1.8*h/m)
        rows.append(dict(t=t, norm2=str(inv[t][t]), mean=round(float(y.mean()), 8),
                         tail=round(tail, 8), lower=q))
    return rows
