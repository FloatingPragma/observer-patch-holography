"""Certified gap from two heat-randomized readings of one SU(2) square.

The source is K = -Delta_{S^3} + 4(1-cos(theta)) on class functions.
The preparation check uses positivity of the potential and the first
electric energy 3, never the interacting gap. The inference reads only
the noisy joint table and calibration data. All bounds use integers.
"""

import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise
from math import factorial

S = 10**38
PI = 314159265358979323846264338327950288419
Q = 1023
CUT = 256
GRID = 10**27
ERROR = F(1, 10**20)
# s = log(1024/1023), tau = 2s.
T0 = 2 * sum(F(1, j * (Q + 1) ** j) for j in range(1, 14))
T1 = T0 + F(2, Q * (Q + 1) ** 13)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def preparation():
    """Propose a finite positive-energy-filtered input and certify its residual."""
    import mpmath as mp

    size = 28
    with mp.workdps(75):
        h = mp.diag([j * (j + 2) + 4 for j in range(size)])
        for j in range(size - 1):
            h[j, j + 1] = h[j + 1, j] = -2
        _, v = mp.eigsy(h)
        a = [int(mp.nint(v[j, 0] * 10**50)) for j in range(size)]
    norm = sum(x * x for x in a)
    b = [0] + a + [0, 0]
    hq = [(j * (j + 2) + 4) * b[j + 1] - 2 * (b[j] + b[j + 2]) for j in range(size + 1)]
    total = sum(c * z for c, z in zip(a + [0], hq, strict=True))
    mean = F(total, norm)
    res2 = F(sum(z * z for z in hq), norm) - mean**2
    require(mean < F(291, 100) and 0 <= res2 < F(1, 10**80), "trial vector residual")
    # By min-max E1 >= 3. The normalized vector error is below 3e-39.
    return a


@lru_cache(None)
def heat():
    """Floor each multiplication. The error at exponent j is at most j/S."""
    out = [S]
    value, last = S, 0
    for n in range(1, CUT + 2):
        power = n * (n + 2)
        for _ in range(last, power):
            value = value * Q // (Q + 1)
        out.append(value)
        last = power
    # Bound the sup-norm kernel tail by a geometric sum.
    n = CUT + 1
    require(
        F((n + 2) ** 2, (n + 1) ** 2) * F(Q, Q + 1) ** (2 * n + 3) < F(2, 3),
        "geometric ratio",
    )
    require(3 * (n + 1) ** 2 * (value + last) * 10**22 < S, "heat tail")
    return out


def check_pi():
    def arctan(d):
        return sum(F((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(40))

    val = 16 * arctan(5) - 4 * arctan(239)
    require(
        F(PI, S) + F(1, 10**44) < val < F(PI + 1, S) - F(1, 10**44), "Machin interval"
    )
    require(F(20, 5**81) < F(1, 10**44), "arctangent remainder")


def sines(m):
    """Enclose sin(pi j/m) to 3/S by reflection and a Taylor polynomial."""
    check_pi()
    require(F(2**55, factorial(55)) < F(1, S), "sine remainder")
    table = []
    for j in range(m // 2 + 1):
        x = F(PI * j, S * m)
        poly = sum(
            (-1) ** i * x ** (2 * i + 1) / factorial(2 * i + 1) for i in range(27)
        )
        table.append(int(poly * S))
    return (table + table[-2:0:-1]) + [-x for x in (table + table[-2:0:-1])]


def coefficients(m):
    if m not in (16, 32, 64, 128):
        raise ValueError("Use a supported even cell count")
    sin = sines(m)

    def endpoint(n, j):
        if n == 0:
            return S * j // m
        return sin[(n * j) % (2 * m)] * S // (PI * n)

    rows = []
    for n, w in enumerate(heat()[: CUT + 1]):
        values = [endpoint(n, j) - endpoint(n + 2, j) for j in range(m + 1)]
        rows.append([(y - x) * w // S for x, y in pairwise(values)])
    # Error <= 10^6/S per coefficient. Bound the full probability error.
    require(
        sum(n + 1 for n in range(CUT + 1)) * 10**6 * 10**25 < S, "character truncation"
    )
    require(
        3 * (F(1, 10**22) + F(1, 10**25)) + F(6, 10**39) < ERROR / 2, "likelihood error"
    )
    return rows


def gram(a):
    """Integer numerators of <chi_i chi_j> on a trial preparation."""
    moments = [0] * (2 * CUT + 1)
    for i, x in enumerate(a):
        for j, y in enumerate(a):
            for n in range(abs(i - j), i + j + 1, 2):
                moments[n] += x * y
    prefix = [0, 0]
    for v in moments:
        prefix.append(v + prefix[-2])
    matrix = [
        [prefix[i + j + 2] - prefix[abs(i - j)] for j in range(CUT + 1)]
        for i in range(CUT + 1)
    ]
    return matrix, moments[0]


def table(m, a):
    """Return the joint frequencies in units of 1/GRID, each within ERROR."""
    c = coefficients(m)
    gramian, norm = gram(a)
    cols = list(zip(*c, strict=True))
    tmp = []
    for row in gramian:
        terms = [(i, x) for i, x in enumerate(row) if x]
        tmp.append([sum(x * col[i] for i, x in terms) for col in cols])
    tcols = list(zip(*tmp, strict=True))
    denom = S * S * norm
    require(F(1, GRID) < ERROR / 2, "frequency grid")
    return [
        [sum(x * y for x, y in zip(u, v, strict=True)) * GRID // denom for v in tcols]
        for u in cols
    ]


def positive(matrix, upper):
    """Directed integer Schur complements with a diagonal rounding allowance.

    True with upper=False proves positivity. False with upper=True excludes
    positivity. No conclusion is drawn in the other two cases.
    """
    a = [list(row) for row in matrix]
    n = len(a)
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, i + 1):
                a[i][j] -= a[i][k] * a[j][k] // pivot
            a[i][i] += n if upper else -n
    return True


def side(w, r, upper):
    """Test diag(p)-W-r(diag(p)-p p^T) on the quotient by constants."""
    m = len(w)
    p = list(map(sum, w))
    scale = GRID**2 * r.denominator
    tol = 10 * m * m * (ERROR * scale)
    shift = (int(tol) + 1) * (1 if upper else -1)
    a = [
        [
            (p[i] * GRID * (r.denominator - r.numerator) + shift if i == j else 0)
            - w[i][j] * GRID * r.denominator
            + p[i] * p[j] * r.numerator
            for j in range(i + 1)
        ]
        for i in range(m - 1)
    ]
    return positive(a, upper)


def enclose(w):
    """Prove a bracket for the dimensionless gap 1 - sigma_2^2."""
    lo, hi = F(0), F(1)
    for _ in range(29):
        mid = (lo + hi) / 2
        if side(w, mid, False):
            lo = mid
        elif not side(w, mid, True):
            hi = mid
        else:
            raise ArithmeticError("Insufficient frequency precision")
    require(side(w, lo, False) and not side(w, hi, True), "positivity bracket")
    return lo, hi


def interval(a, b):
    unit = 10**8
    return [int(a * unit // 1), int(-((-b * unit) // 1))]


def infer(w):
    m = len(w)
    require(m in (16, 32, 64, 128), "unsupported angle bins")
    require(all(len(row) == m for row in w), "table dimensions")
    require(w == [list(row) for row in zip(*w, strict=True)], "table symmetry")
    require(all(sum(row) > 0 for row in w), "empty output label")
    require(min(map(min, w)) >= -GRID * ERROR, "negative frequency")
    require(
        abs(sum(map(sum, w)) - GRID) <= m * m * GRID * ERROR, "frequency normalization"
    )
    r0, r1 = enclose(w)
    eta = F(177, 1000)
    require(eta**2 > 16 * T1, "drift estimate")
    # exp(x)<=1/(1-x) and pi<22/7
    ratio = 1 / (1 - 4 * F(22, 7 * m))
    factor = (1 + ratio / (m * m * T0)) / (1 - eta) ** 2
    return {
        "cells": m,
        "joint_entry_radius": str(ERROR),
        "one_minus_second_eigenvalue": [str(r0), str(r1)],
        "repair_rate": interval(r0 / T1, r1 / T0),
        "physical_gap": interval(r0 / (factor * T1), r1 / ((1 - r1) * T0)),
    }


def write_table(path):
    """Save the symmetric display. Zero entries are rounded, not excluded."""
    w = table(128, preparation())
    display = [[max(x, 0) for x in row[: i + 1]] for i, row in enumerate(w)]
    data = {
        "source": "Two independent heat readings given the same SU(2) square, 128 angle bins. Synthetic intervals with nonnegative centers. Lower triangle.",
        "units": str(F(1, GRID)),
        "absolute_radius": str(ERROR),
        "rows": display,
    }
    path.write_text(
        json.dumps(data, separators=(",", ":")).replace("],[", "],\n[") + "\n"
    )


def unpack(data):
    if F(data["units"]) != F(1, GRID) or F(data["absolute_radius"]) != ERROR:
        raise ValueError("Unexpected table units")
    rows = data["rows"]
    if len(rows) != 128 or any(len(row) != i + 1 for i, row in enumerate(rows)):
        raise ValueError("Incomplete table")
    return [[rows[max(i, j)][min(i, j)] for j in range(128)] for i in range(128)]


def report():
    a = preparation()
    return {
        "domain": "One SU(2) Wilson square on class functions, electric coefficient one, angle potential 4(1-cos theta). Synthetic frequency enclosures. Rate and gap endpoints in 1e-8.",
        "rows": [infer(table(m, a)) for m in (16, 32, 64, 128)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
