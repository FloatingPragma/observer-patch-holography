"""Uniform charge-receiver remainder from calibrated line magnitudes alone."""

import cmath
import math


def bound(cal, m, b, L, s):
    z = [
        h * (1 - cmath.exp(1j * s * f))
        for f, h in zip(cal.phi, cal.cross[m, b], strict=True)
    ]
    ell = sum(map(abs, z))
    sigma = sum(z)
    r = [abs(1 - cmath.exp(-1j * L * f)) for f in cal.phi]
    g = cal.cross[m, m]
    u = cal.v[m][L]
    G = sum(g)
    strength = math.exp(-G - abs(sigma.real)) * abs(1 + 3 * u * u) / 64
    error = (
        6
        * abs(u)
        * (
            math.expm1(sum(abs(a) * x for a, x in zip(z, r, strict=True)))
            + math.expm1(2 * ell)
        )
    )
    for sign in (-1, 1):
        w = [abs(k + sign * h) for k, h in zip(g, z, strict=True)]
        error += math.exp(-G - sign * sigma.real) * (
            math.expm1(sum(w))
            + 3
            * abs(u) ** 2
            * math.expm1(sum(x * (1 + y) for x, y in zip(w, r, strict=True)))
        )
    error /= 64
    assert error < 0.024 and strength - error > 0.033
    return sigma, error, strength - error


def gradient(matrix):
    return (
        1j
        * sum(
            n * (matrix[j][i] - matrix[i][j])
            for i, j, n in ((0, 2, 3), (0, 3, 1), (1, 2, -3), (1, 3, 3))
        )
        / 64
    )


def principal(cal, m, L, t, sigma):
    G = sum(cal.cross[m, m])
    u = cal.v[m][L]
    q = cmath.exp(sigma.conjugate() - sigma)
    z = cmath.exp(1j * cal.gap[m] * (t + L) - G)
    return (
        1j
        * (
            3 * (u.conjugate() - u)
            + 3 * (u.conjugate() * q - u * q)
            + z * cmath.exp(-sigma) * (1 + 3 * u**2)
            - z.conjugate()
            * cmath.exp(sigma.conjugate())
            * (1 + 3 * u.conjugate() ** 2)
        )
        / 64
    )
