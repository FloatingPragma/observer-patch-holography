"""Effective resistance of a unit-edge honeycomb torus, in work units."""

from cmath import exp
from math import fsum, pi, sqrt

N = 64


def length(a, b):
    terms = []
    for kx in range(N):
        for ky in range(N):
            qx, qy = 2 * pi * kx / N, 2 * pi * ky / N
            source = [0j, 0j]
            for point, charge in ((a, 1), (b, -1)):
                x, y, z = point
                layer = x + y + z
                assert layer in (0, 1)
                source[layer] += charge * exp(-1j * (qx * x + qy * y))
            u, v = source
            if (kx, ky) == (0, 0):
                terms.append(abs(u - v) ** 2 / 12)
                continue
            factor = 1 + exp(1j * qx) + exp(1j * qy)
            terms.append(
                (
                    3 * (abs(u) ** 2 + abs(v) ** 2)
                    + 2 * (u.conjugate() * factor * v).real
                )
                / (9 - abs(factor) ** 2)
            )
    return sqrt(fsum(terms) / N**2)
