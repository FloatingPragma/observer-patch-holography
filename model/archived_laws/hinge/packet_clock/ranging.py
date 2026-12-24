"""What can be read from one unnumbered Hinge stream, then from three anchors?"""

from fractions import Fraction as Q
from math import isqrt
from typing import NamedTuple


class Reading(NamedTuple):
    front: int
    squared: int
    ratios: tuple


def ratios(a, b):
    n = a + b
    r = Q(a, b + 1) + Q(b, a + 1)
    u = 12 * n - 6
    v = (n + 1) * (72 * n - 30 - 16 * r) - 12 * (u + 12) + 70
    return (u, v)


def parse(u, v):
    """Invert the two tail ratios without a table of directions or a chart."""
    n = Q(u + 6, 12)
    if n < 1 or n.denominator != 1:
        return None
    n = int(n)
    r = Q(72 * n - 30 - Q(v + 12 * (u + 12) - 70, n + 1), 16)
    if r < 0:
        return None
    product = (n + 1) * (n - r) / (r + 2)
    if product.denominator != 1 or not 0 <= 4 * product <= n * n:
        return None
    disc = n * n - 4 * int(product)
    k = isqrt(disc)
    if k * k != disc or (n - k) % 2:
        return None
    return Reading(n, n * n - int(product), (u, v))


def signature(sums):
    """One local sum per pair of deliveries. The parity of the subscription is supplied."""
    x = [int(v) for v in sums]
    y = [
        x[i] - 12 * x[i - 1] + 70 * x[i - 2] - 972 * x[i - 3] + 6561 * x[i - 4]
        for i in range(4, len(x))
    ]
    i = next((k for k, t in enumerate(y) if t), None)
    if not i or i + 2 >= len(y):
        return None
    return Q(y[i + 1], y[i]), Q(y[i + 2], y[i])


def read(sums):
    pair = signature(sums)
    return parse(*pair) if pair is not None else None


def decode_square(squared):
    """Keep every lattice explanation in the reserved band."""
    return [
        ratios(a, n - a)
        for n in range(3, 7)
        for a in range(n // 2 + 1)
        if n * n - a * (n - a) == squared
    ]


def positions(anchors):
    """Coordinates in the basis of the two measured displacements from anchor zero."""
    origin, x, y = anchors
    if not origin.keys() == x.keys() == y.keys():
        raise ValueError("Incompatible panels")
    if any(anchors[i][j] != anchors[j][i] for i in range(3) for j in range(3)):
        raise ValueError("Reciprocity failed")
    a, b = origin[1], origin[2]
    c = Q(a + b - x[2], 2)
    det = a * b - c * c
    if det <= 0 or a <= 0:
        raise ValueError("Degenerate anchors")
    coords = {}
    for j, d in origin.items():
        p = Q(a + d - x[j], 2)
        q = Q(b + d - y[j], 2)
        u = (b * p - c * q) / det
        v = (a * q - c * p) / det
        if u * p + v * q != d:
            raise ValueError("The third range leaves a residual")
        coords[j] = (u, v)
    return (a, b, c), coords


def predict(anchors, senders):
    metric, coords = positions(anchors)
    a, b, c = metric
    result = {}
    for i in senders:
        for j in coords:
            if i == j:
                continue
            x = coords[i][0] - coords[j][0]
            y = coords[i][1] - coords[j][1]
            result[i, j] = decode_square(a * x * x + b * y * y + 2 * c * x * y)
    return result
