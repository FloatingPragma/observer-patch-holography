"""What an exit counter distinguishes when c4 follows each material pulse."""

from fractions import Fraction
from functools import cache
import json
from math import isqrt, log, sqrt

import numpy as np

from . import frame_escape as source

# Gain, then the active indices of source.EDGES in each material booking.
MATCHINGS = ((0, 2, 4, 6), (1, 3, 5, 7), (8,))
ORDERS = {
    "all": (1, (tuple(range(9)),)),
    "matching": (1, MATCHINGS),
    "fast_matching": (3, MATCHINGS),
    "stars": (2, ((0, 1, 4, 5, 8), (2, 3, 6, 7))),
}
SCALE = 2**220
TRIALS = 2**24


def pulse(x):
    """Integer matrix and an upper bound on operator error in units of 1/SCALE."""
    num, den = source.skew_series(x, 108, SCALE)
    return source.rounded(SCALE*num, den), 11


def product(a, b):
    """Both exact matrices are contractions. Rounding adds at most 20/2."""
    x, e = a
    y, f = b
    error = e+f+(e*f+SCALE-1)//SCALE+10
    return source.rounded(x@y, SCALE), error


@cache
def sequence(setting):
    if setting == "simultaneous":
        return (pulse(source.numerator(0, 1)),)*6
    gain, groups = ORDERS[setting]
    field = pulse(np.diag(source.field(0)))
    steps = []
    for group in groups:
        i, j = np.array([source.EDGES[k] for k in group]).T
        links = np.eye(10, dtype=int)[i]-np.eye(10, dtype=int)[j]
        steps.append(product(field, pulse(18*gain*(links.T@links))))
    return tuple(steps)*(6//len(steps))


def no_click(setting, bright=False):
    """Six successive bookings, then one exit check. Optionally remove the exact line."""
    first, *rest = sequence(setting)
    value = first
    for step in rest:
        value = product(step, value)
    q = np.diag([5]*9+[0])
    if bright:
        if setting != "stars":
            raise ValueError("Only the staggered stars have a certified line")
        # Undo its phase at site 8 so the complementary projection is rational.
        twist = pulse(np.diag([0]*8+[18, 0]))
        value = product((twist[0].T, twist[1]), product(value, twist))
        q -= np.outer(source.R, source.R)
    projector = np.kron(np.eye(2, dtype=int), q).astype(object)
    return source.rounded(projector@value[0]@projector, 25), value[1]+10


@cache
def bounds(setting, bright=False):
    """Return rigorous survival brackets and amplitude ceilings at powers of two."""
    checks = {"all": (13, 42, 43, 49), "matching": (13, 25)}.get(setting, (13,))
    result = {}
    value = no_click(setting, bright)
    for k in range(max(checks)+1):
        if k in checks:
            v, error = value
            norm = isqrt(sum((v[:, 0]**2).flat))
            lo = Fraction(max(0, norm-error), SCALE)**2
            hi = Fraction(norm+1+error, SCALE)**2
            ceiling = Fraction(isqrt(sum((v*v).flat))+1+error, SCALE)
            result[k] = (lo, hi, ceiling)
        if k < max(checks):
            value = product(value, value)
    return result


def terminal(setting):
    """Signed early-late counts and a separate local test after one extra step."""
    value = no_click(setting)
    for _ in range(source.POWER):
        value = product(value, value)
    hands, positions = [], []
    for delay, step in enumerate(sequence(setting)[:3]):
        v, error = value
        if error*10**40 >= SCALE:
            raise ArithmeticError("Unresolved overlap")
        x = np.array([complex(a/SCALE, b/SCALE) for a, b in zip(v[:10, 0], v[10:, 0])])
        hands.append(complex(np.exp(1j/12)*x[0]))
        if delay == 1:
            # Move position zero to one and read the signed current towards two.
            x[[0, 1]] = x[[1, 0]]
            x *= np.exp(-1j*np.array(source.field(0))/108)
            a, b = x[1:3]
            x[1:3] = ((a+b-1j*(a-b))/2, (a+b+1j*(a-b))/2)
            # The final c4 is diagonal and leaves these counts unchanged.
            p = abs(x)**2
            positions = [p[1], p[2], p[0]+p[3:].sum(), 1-p.sum()]
        value = product(step, value)
    return hands, np.array(positions)


def run():
    rng = np.random.default_rng(101108)
    report = {}
    for setting in ("simultaneous", *ORDERS):
        z, p = terminal(setting)
        counts = rng.multinomial(TRIALS, p)
        report[setting] = dict(
            survival={2**k: float(lo) for k, (lo, _, _) in bounds(setting).items()},
            quadratures=[[x.real, x.imag] for x in z],
            probabilities=p.tolist(), counts=counts.tolist(),
            contrast=float((counts[1]-counts[0])/TRIALS),
        )
    report["stars"]["bright_bound"] = float(bounds("stars", True)[source.POWER][-1])
    report["radius"] = sqrt(2*log(2*len(report)/.01)/TRIALS)+1e-10
    return report


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
