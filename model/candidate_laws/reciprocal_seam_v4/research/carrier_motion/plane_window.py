"""Two earlier arrays predict one later signed bulk comparison.

Every grid point has two transition meters A and B/2 at resolution 1/2.
Only the calibrated vacuum kernels enter the filter design. The exact
rational certificate applies to all inputs of norm at most one.
"""

import json
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt, sqrt

from mpmath import mp

DEN = 32
GAIN = 2**20
TARGET = (0, 0, 0)
M = mp.clone()
M.dps = 38


def grid(h):
    # Units of 1/32 in clock, first planar and second planar coordinate.
    sign, lag = {"L": (-1, 1), "R": (1, 2)}[h]
    return [
        (-2 * t, sign * 2 * i, j)
        for t, i, j in product(range(lag, lag + 4), range(1, 5), (-3, -1, 1, 3))
    ]


@cache
def kernel(a, b, odd, target):
    # Return real numerator, imaginary numerator, positive denominator.
    # Combined resolution one, target displaced by +1/2.
    t, x, y = (p - q for p, q in zip(a, b, strict=True))
    u = DEN**2 - t * t + x * x + y * y + int(target) * (DEN // 2) ** 2
    v = 2 * DEN * t
    den = u * u + v * v
    if odd:
        return (u * u - v * v) * DEN**4, -2 * u * v * DEN**4, 2 * den**2
    return u * DEN**2, -v * DEN**2, den


def design(sites, odd):
    # Exploit the mirror pairs in y. Round and certify independently
    # of the numerical method used for this regularized Gram solve.
    first = [a for a in sites if a[2] > 0]

    def entry(a, b, target=False):
        x, y, d = kernel(a, b, odd, target)
        return M.mpc(x, y) / d

    g = M.matrix(
        [[entry(a, b) + entry(a, (b[0], b[1], -b[2])) for b in first] for a in first]
    )
    h = M.matrix([entry(a, TARGET, True) for a in first])
    sol = M.lu_solve(g + M.eye(len(first)) / 10**10, h)
    weights = {
        a: [int(M.nint(GAIN * z.real)), int(M.nint(GAIN * z.imag))]
        for a, z in zip(first, sol, strict=True)
    }
    return [weights[t, x, abs(y)] for t, x, y in sites]


def certify(sites, weights, odd):
    # Accumulate real part of c*Gc - 2c*h in exact rationals.
    r = Q(0)
    l1 = 0
    for a, (u, v) in zip(sites, weights, strict=True):
        l1 += isqrt(u * u + v * v) + 1
        x, y, d = kernel(a, TARGET, odd, True)
        r -= Q(2 * (u * x + v * y), GAIN * d)
        for b, (p, q) in zip(sites, weights, strict=True):
            x, y, d = kernel(a, b, odd, False)
            r += Q(x * (u * p + v * q) + y * (v * p - u * q), d * GAIN**2)
    return r, Q(l1, GAIN)


def pulse(site, tilt):
    # A normalized launch at age one half at the forecast instant.
    t, x, y = [s / DEN for s in site]
    c = 2 * sqrt(0.25 - tilt**2)
    d = (1 + 1j * (0.5 + t)) ** 2 + x * x + y * y - tilt**2
    return c / d, 1j * tilt * c / d**2


def response(sites, weights, tilt):
    return sum(
        complex(u, -v) / GAIN * pulse(a, tilt)[j]
        for j, row in enumerate(weights)
        for a, (u, v) in zip(sites, row, strict=True)
    )


def target(tilt):
    return 2 * sqrt(0.25 - tilt**2) / ((1 + 0.5j) ** 2 + (0.5 - 1j * tilt) ** 2)


def ceiling(x, scale):
    return -((-x.numerator * scale) // x.denominator)


def report(home):
    sites = grid(home)
    bank = [design(sites, odd) for odd in (False, True)]
    a, x = certify(sites, bank[0], False)
    b, y = certify(sites, bank[1], True)
    err = 1 + a + b
    bound = Q(isqrt(ceiling(err, 10**12)) + 1, 10**6)
    assert 0 < err < bound**2
    price = x + y
    total = bound + price / 10**6
    assert total < Q(1, 8)
    trials = []
    for g in (3 / 8, -3 / 8):
        got = response(sites, bank, g)
        ref = target(g)
        assert abs(got - ref) < float(bound)
        trials.append(
            {
                "gamma": g,
                "forecast": [round(q, 10) for q in (got.real, got.imag)],
                "direct": [round(q, 10) for q in (ref.real, ref.imag)],
            }
        )
    assert abs(target(3 / 8) - target(-3 / 8)) > 0.28
    return {
        "settings": len(sites) * 2,
        "weights": bank,
        "norm_error_millionths": ceiling(bound, 10**6),
        "sum_moduli_below": ceiling(price, 1),
        "total_millionths": ceiling(total, 10**6),
        "trials": trials,
    }


def make():
    return {
        "scope": "Calculated means, regular patch transition sector, width 1/2 per meter. Complex reading error 1e-6.",
        "denominator": GAIN,
        "grid_denominator": DEN,
        "target_depth": 0.5,
        "homes": {h: report(h) for h in ("L", "R")},
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
