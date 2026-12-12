"""Verify the one-step occupation bound without fitting modes or sampling trials."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt
import json
from pathlib import Path
import sys

import sympy as sy

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from modes import field, need


def exp_minus(x, degree):
    return sum((-x) ** i / factorial(i) for i in range(degree + 1))


def check():
    data = json.loads(Path(__file__).with_name("echo.json").read_text())
    _, m, _ = field.load(field.MOUNT)
    edges, _, opening, c = field.incidence(m)
    need(
        data["manifest_sha256"] == field.MANIFEST
        and edges[71] == (1597173417, 1597173422)
        and opening[71] == -3,
        "Preparation",
    )
    C = sy.Matrix(c.tolist())
    K = C.T * C
    I = sy.eye(27)
    for A in [K - 2 * I, 9 * I - K]:
        _, diag = A.LDLdecomposition(hermitian=False)
        need(all(d > 0 for d in diag.diagonal()), "Spectrum")
    # For 2 < k < 9 the eigenvalues of R lie in (0,55/72).
    R = 288 * I - 36 * K + K * K
    q = -3 * C[71, :].T
    v = q
    partial = Q(0)
    for i in range(96):
        partial += Q(int(q.dot(v)) * comb(2 * i, i), 1152**i)
        v = R * v
    tail = int(q.dot(q)) * Q(55, 72) ** 96 / (1 - Q(55, 72))
    root = isqrt(8 * 10**32)
    lo = partial * 10**16 / (324 * (root + 1))
    hi = (partial + tail) * 10**16 / (324 * root)
    need(
        lo - Q(1, 10**14) < Q(data["echo_norm_squared"]) < hi + Q(1, 10**14),
        "Mode calculation",
    )
    # Upper bound on the dark probability and lower bound on one occupation.
    pmax = (1 - exp_minus(hi / 2, 7)) / 2
    lower = lo * exp_minus(hi, 7) / (4 * pmax)
    need(lower > Q(98227, 100000), "Single occupation")
    print("M interval", float(lo), float(hi), "P(1 | dark) >", float(lower))
    # Direct Poisson weights with no centering. Vacuum alone interferes.
    M = data["echo_norm_squared"]
    import math

    p0 = (1 - math.exp(-M / 2)) ** 2 / 4
    p = [p0] + [math.exp(-M) * M**i / (4 * factorial(i)) for i in range(1, 18)]
    need(
        abs(sum(p) - data["corrected"]["dark"]) < 1e-14
        and abs(p[1] / sum(p) - data["corrected"]["one"]) < 1e-13,
        "Fock probabilities",
    )


if __name__ == "__main__":
    check()
