"""Verify a short description of any pair of charged returns on one grant.

The eigensolver only suggests prices and columns. Test the columns against all
157 legal words using integer products and certified input enclosures.
"""

from itertools import permutations
from math import factorial
from functools import lru_cache
import json
import numpy as np
from mpmath import iv
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ..counted_pool.counted import COUNTS

D = 10**8
GRID = 10**5
# Upper bounds (milli-nats) on the expected price including all rounding.
BUDGET = {5: [1325, 2, 635, 635, 1053], 2: [1080, 2, 541, 541, 1080]}
CLASSES = [-1, 0, 1, 11, 2]


def pulses():
    """Rebuild the two blocks with interval arithmetic, including the port order."""
    vertices = oriented_cell_frames()
    eye = iv.eye

    def normalized(w):
        g = (1 + sp.sqrt(5)) / 2
        table = {sp.S.Zero: iv.mpf(0), sp.S.One: iv.mpf(1)}
        for sign in (1, -1):
            table[sign * g] = (1 + iv.sqrt(5)) * sign / 2
            table[sign * g.xreplace({sp.sqrt(5): -sp.sqrt(5)})] = (
                (1 - iv.sqrt(5)) * sign / 2
            )
        table[-sp.S.One] = iv.mpf(-1)
        v = iv.matrix([table[x] for x in w])
        return v / iv.sqrt((v.T * v)[0, 0])

    def rotation(p, s):
        v, w = [normalized(block[:, p]) for block in vertices]
        x, y, z = v
        j = iv.mpc(0, 1)
        cross = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        colour = (eye(3) - v * v.T - cross * j) / 2
        x, y, z = w
        weak = iv.matrix([[1 + z, x - y * j], [x + y * j, 1 - z]]) / 2
        a = (iv.sqrt(3) + j * s) / 2 - 1
        return eye(3) + colour * a, eye(2) + weak * ((iv.sqrt(3) - j * s) / 2 - 1)

    return {(p, s): rotation(p, s) for p in range(12) for s in (1, -1)}


def words():
    turns = pulses()
    menu = [(iv.eye(3), iv.eye(2)), *turns.values()]
    for a, b in permutations(range(12), 2):
        menu.append(tuple(y * x for x, y in zip(turns[a, 1], turns[b, 1])))
    return menu


def enclose(x):
    """Each real coordinate of a normalized tensor is within 1/D."""
    i = round(float(x.mid) * D)
    assert i - 1 < x * D and x * D < i + 1
    return i


def rounded(menu, n):
    real = []
    imag = []
    for turn in menu:
        row = [v for m in turn[(n == 2) :] for v in m]
        assert len(row) == (13 if n == 5 else 4)
        vals = [
            x * y * (1 if i == j else iv.sqrt(2)) / n
            for i, x in enumerate(row)
            for j, y in enumerate(row)
            if j >= i
        ]
        real.append([enclose(v.real) for v in vals])
        imag.append([enclose(v.imag) for v in vals])
    return np.array(real, dtype=np.int64), np.array(imag, dtype=np.int64)


def suggest(rows):
    """Free choice of frame to minimize worst expected price. No proof uses convergence."""
    weights = np.ones(len(rows)) / len(rows)
    for _ in range(85):
        val, V = np.linalg.eigh((rows.conj().T * weights) @ rows)
        price = np.ceil(-np.log(np.maximum(val, 1e-12)) * GRID + 3).astype(np.int64)
        cost = (abs(rows @ V) ** 2) @ (price / GRID)
        weights *= np.exp(cost - cost.max())
        weights /= weights.sum()
    return (
        np.rint(V.real * D).astype(np.int64),
        np.rint(V.imag * D).astype(np.int64),
        price,
    )


@lru_cache(None)
def mass(t):
    # Upper bound on 10^15 exp(-t/GRID), via the first 81 terms of exp(+x).
    assert 0 <= t <= 28 * GRID
    num, den = 1, 1
    for k in range(80, 0, -1):
        den *= k * GRID
        num = t * num + den
    assert den == factorial(80) * GRID**80
    return (den * 10**15 + num - 1) // num


def certify(x, y, a, b, price, limit):
    # Bounds below ensure no overflow even before cancellation in signed products.
    m = len(price)
    assert m in (91, 10) and a.shape == b.shape == (m, m)
    assert x.shape == y.shape and x.shape[1] == m
    for u in (x, y, a, b):
        assert u.dtype == np.int64 and -D <= u.min() <= u.max() <= D
    assert 4 * m * D**2 < 2**63
    assert sum(mass(int(v)) for v in price) <= 10**15
    re = a.T @ a + b.T @ b - np.eye(m, dtype=np.int64) * D**2
    im = a.T @ b - b.T @ a
    # Real plus imaginary row sum bounds operator norm. The polar unitary
    # moves the rounded frame by < 1e-5 in operator norm.
    assert (
        max(sum(abs(int(k)) for k in row) for row in np.hstack((re, im)))
        < D**2 // 10**5
    )
    u = x @ a - y @ b
    v = x @ b + y @ a
    costs = [
        sum(
            (int(c) ** 2 + int(d) ** 2) * int(t)
            for c, d, t in zip(r, s, price, strict=True)
        )
        for r, s in zip(u, v, strict=True)
    ]
    # Norm error at the detector < 1.1e-5. The price is at most 28. Charge
    # .0007 nats for its expectation error, including the rounded input.
    assert max(costs) * 10**4 < (10 * limit - 7) * D**4 * GRID, (
        m,
        limit,
        max(costs) / D**4 / GRID,
    )
    return len(costs)


def run():
    old = iv.dps
    iv.dps = 35
    try:
        menu = words()
        out = []
        for n in (5, 2):
            x, y = rounded(menu, n)
            for label, limit in zip(CLASSES, BUDGET[n], strict=True):
                take = COUNTS == label if label >= 0 else COUNTS >= 0
                a, b, t = suggest((x[take] + 1j * y[take]) / D)
                length = certify(x[take], y[take], a, b, t, limit)
                out.append([n, label, length, len(t), limit])
        return out
    finally:
        iv.dps = old


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run()))
