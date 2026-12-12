"""Infer the conditional modular response and check its enclosure with integers."""

from fractions import Fraction as Q
from math import isqrt

import mpmath as mp
import numpy as np

from .pulses import GRID, require

UNIT = 10**32
TOL = Q(1, 10**21)


def encode(x):
    return np.array(
        [[int(mp.nint(e * UNIT)) for e in row] for row in x.tolist()], dtype=object
    )


def propose(X, P):
    """Only propose a congruence. No accuracy guarantee is needed here."""
    n = len(X)
    with mp.workdps(48):
        ip = (mp.matrix(P.tolist()) / GRID) ** -1
        x = mp.matrix(X[1:, 1:].tolist()) / GRID
        j = mp.matrix(n - 1, n)
        for i in range(n - 1):
            j[i, 0], j[i, i + 1] = -1, 1
        b = mp.cholesky(x) ** -1
        ev, V = mp.eigsy(b * j * ip * j.T * b.T / 4)
        W = encode(j.T * b.T * V)
        W[0, :] = -W[1:].sum(axis=0)
        return W, encode(ip), encode(ev).ravel()


def norm(a, scale):
    return Q(max(np.abs(a).sum(axis=1)), scale)


def certify(X, P, proposal):
    """Enclose the resolvent uniformly on [0,1] relative to a diagonal form."""
    w, z, lam = proposal
    n = len(P)
    require(
        not np.any(w.sum(axis=0)) and np.all((lam > 0) & (lam < UNIT)),
        "Gauge and spectrum",
    )
    # Residual of inverse of the *true* P, including acquisition uncertainty.
    zn = norm(z, UNIT)
    e = (
        norm(P @ z - np.eye(n, dtype=object) * (GRID * UNIT), GRID * UNIT)
        + n * TOL * zn
    )
    require(e < 1, "Flux inverse")
    ip_error = zn * e / (1 - e)
    size = norm(w, UNIT) * norm(w.T, UNIT)
    dx = (
        norm(
            w.T @ X @ w - np.eye(n - 1, dtype=object) * (GRID * UNIT**2), GRID * UNIT**2
        )
        + n * TOL * size
    )
    dy = (
        norm(w.T @ z @ w - 4 * np.diag(lam) * UNIT**2, 4 * UNIT**3)
        + size * ip_error / 4
    )
    floor = Q(UNIT - max(lam), UNIT)
    err = (dx + dy) / floor
    require(dx < 1 and err < 1, "Relative resolvent error")
    return floor, err


def integral(lam):
    """Enclose atanh(sqrt(lambda))/sqrt(lambda) by rational intervals."""
    digits = 10**38
    j = isqrt(lam * digits**2 // UNIT)
    require(0 < j < digits - 1, "Integral endpoint")
    # Positive series after the half-angle substitution, with all operations
    # on the dimensionless squared argument rounded outwards.
    lo, hi = lam * digits // UNIT, lam * digits // UNIT + 1
    faclo = fachi = digits
    while hi * 2 > digits:
        a = isqrt((digits - hi) * digits)
        b = isqrt((digits - lo) * digits) + 1
        faclo = faclo * 2 * digits // (digits + b)
        fachi = fachi * 2 * digits // (digits + a) + 1
        lo = lo * digits**2 // (digits + b) ** 2
        hi = hi * digits**2 // (digits + a) ** 2 + 1
    lower = upper = 0
    for k in reversed(range(128)):
        lower = digits // (2 * k + 1) + lo * lower // digits
        upper = digits // (2 * k + 1) + hi * upper // digits + 2
    return Q(lower * faclo, digits**2), Q((upper + 2) * fachi, digits**2)


def enclosure(X, P, labels):
    """Action-normalized 3-third pulses on the pole and two separate loops."""
    guess = propose(X, P)
    w, _, lam = guess
    floor, err = certify(X, P, guess)
    low, high = zip(*(integral(x) for x in lam), strict=True)

    def response(vector):
        # One half of the squared displacement 3/sqrt(18) in the quadratic K.
        squares = [Q(x * x, 4 * UNIT**2) for x in vector]
        return (
            sum(q * y for q, y in zip(squares, low, strict=True)) / (1 + err),
            sum(q * y for q, y in zip(squares, high, strict=True)) / (1 - err),
        )

    r, a, b = [w[labels.index(i)] for i in (0, 1, 289)]
    limits = dict(
        pole=response(r),
        single=response(a),
        other=response(b),
        together=response(a + b),
        opposite=response(a - b),
    )
    on, off = limits["together"], limits["opposite"]
    limits["difference"] = on[0] - off[1], on[1] - off[0]

    def outward(pair):
        x, y = pair
        return [float(x * 10**8 // 1) / 10**8, -float(-y * 10**8 // 1) / 10**8]

    return dict(
        faces=len(labels),
        spectral_margin=float(f"{float(floor):.6g}"),
        relative_allowance=float(f"{float(err):.6g}"),
        bounds={k: outward(x) for k, x in limits.items()},
    )
