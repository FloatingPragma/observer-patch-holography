"""Finite checks of the scalar modular bands. Run python3 -IBS check.py."""

from cmath import exp
from math import cos, isclose, pi, sin


def ordinary():
    # Independent Laurent expansion of (1-qz)^(-2)(1-q/z)^(-2).
    for degree in range(101):
        weights = {
            2 * a - degree: (a + 1) * (degree - a + 1) for a in range(degree + 1)
        }
        for ell in range(degree + 1):
            # chi_l contains z^l, z^(l-2), ... , z^(-l) once each.
            c = weights.get(ell, 0) - weights.get(ell + 2, 0)
            if (degree - ell) % 2:
                assert c == 0
            else:
                assert c == ell + 1
                freq = degree + 2
                assert abs(exp(1j * pi * freq) * (-1) ** ell - 1) < 1e-12


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1) ** i * value * determinant([r[:i] + r[i + 1 :] for r in matrix[1:]])
        for i, value in enumerate(matrix[0])
    )


def row(m, angle, g=1):
    if m == 1:
        return (1,)
    if m == 2:
        return cos(angle), sin(angle)
    return 1, g * cos(angle), g * sin(angle)


def passages():
    for u in (0, 0.125, 0.373, 0.5, 0.9):
        c = cos(pi * u)
        s = sin(pi * u)
        for g in (-1, 0, 0.125, 3):
            for m, target in enumerate((1, s, 2 * g * g * s * (1 - c)), 1):
                for first in (-2, 0, 3):
                    rows = [row(m, j * pi * u, g) for j in range(first, first + m)]
                    assert isclose(determinant(rows), target, abs_tol=1e-12)
    # Check the held reading directly on cylinder modes of both charges.
    for sign in (-1, 0, 1):
        for ell in range(9):
            for n in range(7):
                freq = ell + 2 + 2 * n + sign / 2
                t = [(-1) ** (ell * j) * exp(1j * freq * j * pi) for j in range(4)]
                assert abs(t[3] - (t[0] - t[1] + t[2])) < 1e-12


def witness(x, w):
    # Compact C^15 test bump b = sin(y)^16. f=(b'''+u^2 b')/(p*k^3).
    # J lies beyond the final half passage for the measured band [0,(m-1/2)pi].
    if not pi / 2 < x < 7 * pi / 8:
        return (0.0,) * len(w)
    u, p, k = 0.5, 16, 8 / 3
    y = k * (x - pi / 2)
    s, c = sin(y), cos(y)
    f = (p - 1) * (p - 2) * s ** (p - 3) * c**3
    f += ((u / k) ** 2 - (3 * p - 2)) * s ** (p - 1) * c
    if len(w) == 1:
        return (f * w[0],)
    a, b = w[-2:]
    ca, sa = cos(u * x), sin(u * x)
    return tuple(f * z for z in (*w[:-2], ca * a - sa * b, sa * a + ca * b))


def truncate(w):
    # Sample once for coefficients, then evaluate on a different grid.
    m, count, cutoff = len(w), 1024, 64
    grid = [i * pi / count for i in range(count)]
    columns = list(zip(*(witness(x, w) for x in grid), strict=True))
    assert all(abs(sum(col) / count) < 1e-12 for col in columns)
    coeffs = []
    for n in range(1, cutoff + 1):
        wave = [exp(-2j * n * x) for x in grid]
        coeffs.append([dot(wave, col) / count for col in columns])

    observed = held = error = 0.0
    for i in range(513):
        x = (i + 0.5) * pi / 513
        wave = [exp(2j * n * x) for n in range(1, cutoff + 1)]
        approx = [2 * dot(wave, col).real for col in zip(*coeffs, strict=True)]
        actual = witness(x, w)
        error = max(error, *(abs(a - b) for a, b in zip(actual, approx, strict=True)))
        for j in range(m):
            t = x + j * pi
            measured = row(m, t / 2)
            signal = abs(dot(measured, approx))
            if t < (m - 0.5) * pi:
                assert abs(dot(measured, actual)) < 1e-12
                observed = max(observed, signal)
            else:
                held = max(held, signal)
    print(
        f"{m} passages: grid error {error:.3g}, in band {observed:.3g}, held {held:.3g}"
    )
    assert error < 1e-8 and observed < 1e-8 and held > 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ordinary()
    passages()
    for direction in ((1,), (0, 1), (1, -1, -1)):
        truncate(direction)
