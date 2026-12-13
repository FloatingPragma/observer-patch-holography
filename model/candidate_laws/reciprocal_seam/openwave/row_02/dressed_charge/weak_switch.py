"""What an isolated switch has to supply at the start of the undriven passage."""

import json
from math import log, sqrt

import numpy as np
from sympy import Rational

from . import weak_corridor as c

SEED = 79044661258071
PORTS = (0, 8)


def compression():
    """Traces and the reflection-odd block with exact pair matrices."""
    w = c.w
    h, a, z = w.chamber()
    b = 10*a-h@a
    count = np.isin(np.array(w.WORDS), PORTS).sum(axis=1)
    lift = z.T@(count[:, None]*z)
    m, = [r for r in c.ports.fix(PORTS) if any(r != np.arange(12))]
    perm = [w.PAIRS.index(tuple(sorted((m[i], m[j])))) for i, j in w.PAIRS]
    # The lift has squared norm 66 on the selected line.
    i, j = a-a[perm], b-b[perm]
    delta = 2*lift-66*np.eye(len(a), dtype=np.int64)
    if (10*a@delta@i+b@delta@j).any() or (a@delta@j+b@delta@i).any():
        raise ArithmeticError("Check odd component")
    u, v = a@lift, b@lift
    if np.trace(v) or np.trace(u@v) or np.trace(i) != 240 or np.trace(j):
        raise ArithmeticError("Check traces")
    return (Rational(int(np.trace(u)), 3960),
            Rational(int(np.trace(10*u@u+v@v)), 10*3960**2))


def floor():
    first, second = compression()
    if first != 2 or second != Rational(16889, 15125):
        raise ArithmeticError("Check compressed occupation")
    lo = .5-sqrt(float((second-1)/2))
    return dict(occupation=lo, mean=(lo+1/6)/2, spread=sqrt((2*lo-lo**2)/4+11/144))


def visits(word):
    basis = c.t.delivery.f.star.basis()
    v = basis@basis[c.w.WORDS.index(word)]
    v /= np.linalg.norm(v)
    n = np.isin(np.array(c.w.WORDS), PORTS).sum(axis=1)
    return np.convolve(np.bincount(n, v*v, minlength=3), [5/6, 1/6])


def run():
    rng = np.random.default_rng(SEED)
    rate, blocks = c.p.source(True)
    rows = []
    for word in (c.p.g.TRIPLE, c.ports.move(c.p.g.TRIPLE, c.ports.TURN)):
        weights = visits(word)
        n = int(rng.binomial(c.p.STARTS, rate*10/12*6/12, blocks).sum())
        counts = rng.multinomial(n, weights/weights.sum())
        k = np.arange(4)
        u = float(counts@k/(2*n))
        v = float(counts@(k*(k+1))/(4*n))
        r = sqrt(log(8192/.01)/(2*n))+1e-9
        a, b = u-1.5*r, u+1.5*r
        low, high = v-3*r-b*b, v+3*r-a*a
        rows.append(dict(word=word, failure=blocks*c.p.STARTS-n, counts=counts.tolist(),
                         mean=[a, b], variance=[low, high], spread=[sqrt(low), sqrt(high)]))
    return dict(seed=SEED, floor=floor(), measurements=rows)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
