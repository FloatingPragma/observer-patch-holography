"""Rational enclosures for the finite response on a shared two-plane and 11 normals."""

from fractions import Fraction as F

import numpy as np

from .. import panel
from ..matter import equal


def atan(x, n=40):
    # Positive x below 1. Bound the omitted alternating series by its first term.
    lower = sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(n))
    assert n % 2 == 0 and 0 < x < 1
    return lower, lower + x ** (2 * n + 1) / (2 * n + 1)


def factor():
    a, b = atan(F(1, 5))
    c, d = atan(F(1, 239))
    lo, hi = 16 * a - 4 * d, 16 * b - 4 * c
    return 4 / (3 * hi), 4 / (3 * lo)


def scale(f):
    t, x, y, _ = f.normal
    return (t + F(3, 5) * x + F(4, 5) * y) ** 2


def curvature(z, lam, E, plane=False, full=True):
    """K_yz - 1 for either X tilt, or sum K - 3 for any normal.

    E is the signed effective drive including both copies' attenuation.
    For the shared YZ plane m is the squared projection of b.
    """
    v = E * lam / 168
    w = z * v / (1 + 4 * v * v)
    d = z * E / 14 * (1 - 4 * v * v) / (1 + 4 * v * v) ** 2
    copies = 1 if plane else 3
    m = F(16, 25) if plane else 2 * lam
    base = (1 + 2 * w) ** 2
    simple = (-4 * copies * w * w + d * m) / base
    if not full:
        return simple
    return simple + 8 * (copies * w * w + w * d * m) / (base * (1 - 4 * w * w))


def coefficients():
    settings = panel.settings()
    u = [f.normal for f in settings]
    tab = panel.interval.inverse(
        np.array(
            [
                [v[i] * v[j] * (1 + (i != j)) for i, j in panel.interval.MONOMIALS]
                for v in u[:10]
            ],
            dtype=object,
        )
    )
    held = [u[-1][i] * u[-1][j] * (1 + (i != j)) for i, j in panel.interval.MONOMIALS]
    weights = list(held @ tab) + [F(-1)]
    assert sum(map(abs, weights)) < 6
    return list(map(scale, settings)), weights


def defects(full=True):
    lo, hi = factor()
    z = (lo + hi) / 2
    lam, weights = coefficients()
    assert sum(x * y for x, y in zip(lam, weights, strict=True)) == 0
    rows = {}
    for sign in [1, -1]:
        E = sign * equal.D**2 / 36
        planes = [curvature(z, x, E, True, full) for x in lam[1:3]]
        rows[sign] = (
            planes[0] - planes[1],
            sum(
                w * curvature(z, x, E, False, full)
                for x, w in zip(lam, weights, strict=True)
            ),
        )
    rows["odd"] = tuple((x - y) / 2 for x, y in zip(rows[1], rows[-1], strict=True))
    # Each curvature has |d/dz| < 1 in this box. This also covers subtraction.
    radius = 6 * (hi - lo)
    assert all(abs(x) > radius for pair in rows.values() for x in pair)
    return rows, radius


def small(full):
    """Signed fixed-volume coefficient divided by the action ticket, rest, gain 1."""
    lo, hi = factor()
    z = (lo + hi) / 2
    E = F(1, 36)
    a = curvature(z, F(1), E, False, full)
    b = curvature(z, F(1), -E, False, full)
    error = 2 * (hi - lo)
    assert abs(a - b - 2 * z * E / 7) > error
    return 7 * (a - b) / (2 * z * E)


if __name__ == "__main__":
    for mode in True, False:
        print("small-ball ratio", float(small(mode)))
        rows, radius = defects(mode)
        print("full", mode, "absolute error below", float(radius))
        for sign, row in rows.items():
            print(sign, *map(float, row))
