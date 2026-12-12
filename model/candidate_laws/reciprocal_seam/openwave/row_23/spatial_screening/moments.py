"""Enclose the static crossing on the infinite ladder using two trial vectors."""

from fractions import Fraction as F
from math import ceil, floor
from ..mobile_response import bound
from ..mobile_response.read_ramps import certificate

# Twice cos(2πj/10). For j=1 and 2 use (sqrt(5) ± 1)/2.
ROOT = F(2236067977499789, 10**15)
assert ROOT**2 < 5 < (ROOT + F(1, 10**15)) ** 2
A = (ROOT + 1) / 2
C = [2, A, A - 1, 1 - A, -A, -2, -A, 1 - A, A - 1, A]


def square(a, k):
    # Squared Fourier amplitude of a real, possibly signed vector at bin k.
    sums = [sum(a[i::10]) for i in range(10)]
    return sum(
        x * y * C[k * (i - j) % 10]
        for i, x in enumerate(sums)
        for j, y in enumerate(sums)
    ) * F(1, 2)


def display(a, b):
    return [floor(10**6 * a) / 1e6, ceil(10**6 * b) / 1e6]


def bracket(b):
    trial = bound.vectors(b)
    (lo, hi), _, _, _ = bound.certify(b, trial)
    second = F(bound.LINES[b][2][0] - bound.LINES[b][0][1], 10**6)
    g, h = [[F(i, bound.D) for i in v] for _, v in trial]
    p = [x * x for x in g]
    t = [x * y for x, y in zip(g, h)]
    assert sum(p) < F(10001, 10000) and sum(map(abs, t)) < F(10001, 10000)
    # Uniform-field moments. Each vector has l² error < 10^-7.
    # ||n δg|| < 2e-6 by confining energy and the residual.
    w = sum(x * (i - 24) ** 2 for i, x in enumerate(p))
    mu = sum(x * (i - 24) for i, x in enumerate(p))
    assert w < 4
    var = w - mu**2
    vlow, vhigh = var - F(1, 10000), var + F(1, 10000)
    _, (slow, shigh) = certificate(b)
    first = sum(x * y for x, y in zip(g, g[1:])) / 2
    err = F(1, 100000)
    rows = []
    half, unit = [], []
    for k in range(1, 6):
        norm = 2 - C[k]
        total = (1 - square(p, k)) / norm
        line = square(t, k) / norm
        a = max(F(), line - err)
        rem = total - line
        assert rem > 2 * err
        den = first + err - a * lo
        assert den > 0
        lower = (a / hi + (rem - 2 * err) ** 2 / den) / 5
        upper = ((line + err) / lo + (rem + 2 * err) / second) / 5
        if 2 * upper < slow:
            half.append(k)
        else:
            assert 2 * lower > shigh
        if (norm - err) * vlow > 1:
            unit.append(k)
        else:
            assert (norm + err) * vhigh < 1
        rows.append(
            [
                k,
                display(total - err, total + err),
                display(a, line + err),
                display(lower, upper),
            ]
        )
    assert half == unit == list(range(3 - b, 6))
    return dict(
        variance=display(vlow, vhigh),
        static_uniform=display(slow, shigh),
        k_total_line_static=rows,
        static_half=half[0],
        width_bin=unit[0],
    )
