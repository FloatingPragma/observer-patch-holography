"""Sharp arm and central comparisons on fresh copies of a registered v5 guide."""

from fractions import Fraction as F
from functools import cache
from itertools import product

import numpy as np

from .... import dynamics as law

STOPS = tuple(range(1, 49))
LATE = (53, 79, 127, 193)
LAUNCHES = ("vac", "N0", "F0", "N1", "N2")
CAL = tuple(product(LAUNCHES, repeat=2))
HELD = tuple(
    product(("N3", "F1", "P0", "S4", "P3"), ("F3", "P0", "S3", "N7", "P4"))
) + (
    ("N1", "F1"),
    ("F1", "N1"),
    ("P0", "vac"),
    ("vac", "P0"),
    ("P5", "F0"),
    ("F0", "P5"),
    ("N9", "N9"),
    ("N17", "S15"),
)
FIVE = ((0, 1), (1, 2), (2, 3), (3, 4))
ARM = ((0, 1), (1, 2))
TAPS = (((0, 1), (0, 2)), ((0, 2), (0, 1)))


def visit(x, y, perm):
    """One neutral comparison on Gaussian integer numerators, denominator doubles."""
    return x + y + x[perm] - y[perm], y - x + x[perm] + y[perm]


def route(n, i, j):
    bits = (1 << i) | (1 << j)
    return [w ^ bits if ((w >> i) ^ (w >> j)) & 1 else w for w in range(1 << n)]


def amplitudes(at, edges, steps):
    x = np.zeros(3, dtype=object)
    x[at] = 1
    y = np.zeros_like(x)
    for k in range(steps):
        i, j = edges[k % len(edges)]
        p = list(range(3))
        p[i], p[j] = j, i
        x, y = visit(x, y, p)
    return x, y


def coordinates(a, b, vac, r, s):
    """Linear combination of five probe tests. The final two have relative phases 0 and pi/2."""
    return vac, a - r - s, b - r - s, 2 * r, 2 * s


@cache
def preparation(name):
    if name == "vac":
        return (1, 0, 0, 0, 0)
    n = int(name[1:])
    # The first public load comparisons are made only for the primary family P.
    weights = {
        "N": [1, 0, 0],
        "F": [0, 1, 0],
        "S": [0, 0, 1],
        "P": [F(1, 2), F(1, 4), F(1, 4)],
    }
    out = [0] * 5
    for at, w in enumerate(weights[name[0]]):
        if not w:
            continue
        x, y = amplitudes(at, ARM, n)
        a, b, c = x * x + y * y
        r = x[0] * x[1] + y[0] * y[1]
        s = x[0] * y[1] - y[0] * x[1]
        assert a + b + c == 4**n
        out = [
            z + w * F(t, 4**n)
            for z, t in zip(out, coordinates(a, b, c, r, s), strict=True)
        ]
    assert sum(out) == 1
    return tuple(out)


# Probe basis for evaluating effects. Only LAUNCHES are used to calibrate.
PROBES = ((0, 0, 1), (1, 0, 0), (0, 1, 0), (1, 1, 0), (1, 1j, 0))


@cache
def arm(side):
    """Columns are a constant and occupation at near, far, one arm contact and a second route."""
    values = []
    for i, (a, b, _) in enumerate(PROBES):
        d = 1 + (i >= 3)

        def terminal(edges, n, a=a, b=b, d=d):
            xr, yr = amplitudes(0, edges, n)
            xf, yf = amplitudes(1, edges, n)
            z = a * complex(xr[0], yr[0]) + b * complex(xf[0], yf[0])
            return F(int(z.real) ** 2 + int(z.imag) ** 2, d * 4**n)

        values.append(
            [
                1,
                F(int(abs(a) ** 2), d),
                F(int(abs(b) ** 2), d),
                terminal(ARM, 1),
                terminal(TAPS[side], 3 - side),
            ]
        )
    return np.array(values, dtype=object)


@cache
def central():
    """First and delayed central readings by integer arithmetic on all binary words."""
    x = np.zeros((32, 25), dtype=object)
    y = np.zeros_like(x)
    denom = []
    for k, (i, j) in enumerate(product(range(5), repeat=2)):
        a, b, v = PROBES[i]
        c, d, w = PROBES[j]
        for pair in product(((2, a), (1, b), (0, v)), ((8, c), (16, d), (0, w))):
            (u, g), (p, h) = pair
            z = g * h
            x[u + p, k] = int(z.real)
            y[u + p, k] = int(z.imag)
        denom.append(1 << (int(i >= 3) + int(j >= 3)))
    swaps = [route(5, i, j) for i, j in FIVE]
    out = []
    for t in range(1, max(LATE) + 1):
        for p in swaps:
            x, y = visit(x, y, p)
        if t in STOPS + LATE:
            q = x * x + y * y
            scale = 1 << (8 * t)
            assert list(q.sum(axis=0)) == [scale * d for d in denom]
            seen = q[[z for z in range(32) if z & 4]].sum(axis=0)
            out.append([F(z, scale * d) for z, d in zip(seen, denom, strict=True)])
    return np.array(out, dtype=object).T


def weights(cases):
    return np.array(
        [
            np.kron(
                np.array(preparation(l), dtype=object),
                np.array(preparation(r), dtype=object),
            )
            for l, r in cases
        ],
        dtype=object,
    )


def expected(cases, early=True):
    a = weights(cases)
    if early:
        return a @ central()[:, : len(STOPS)]
    arms = a @ np.kron(arm(0), arm(1))
    return np.column_stack((arms, a @ central()[:, len(STOPS) :]))


def native(E, stock, links=None):
    if links is None:
        links = [0] * len(E)
    s = law.Sector(E, dict(enumerate(stock)), links)
    assert all(not any(z) for z in s.fluxes)
    return s
