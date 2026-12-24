"""Two phase instruments. Each reads only one projection of a local nine-word report."""

from flint import fmpq as Q
import numpy as np


def total(x):
    return x.sum(axis=0)


def contrast(x):
    return (x - np.roll(x, 1, axis=0)) + (x - np.roll(x, -1, axis=0))


def coefficients(y, b):
    # y = constant + slope * b when two repeated lanes agree.
    left = sum(y[b < 0]) / int(np.sum(b < 0))
    right = sum(y[b > 0]) / int(np.sum(b > 0))
    return (left + right) / 2, (right - left) / 2


def low(first, words):
    b = np.sign(first).astype(int)
    a = int(b.sum())
    if not b.all() or abs(a) != 1:
        raise ValueError("Uncalibrated sum")
    x, z = coefficients(words, b)
    return x + a * z / 5, -a * z / 5


def high(first, words):
    # The orientation of the sole positive outlier fixes the column sign.
    if not np.any(first):
        raise ValueError("No corner contrast")
    b = -np.sign(np.sign(first).astype(int).sum(axis=0))
    a = int(b.sum())
    u = first[:, 0] * int(b[0])
    if (
        not b.all()
        or abs(a) != 1
        or sorted(u) != [-1, -1, 2]
        or np.any(first != u[:, None] * b)
    ):
        raise ValueError("Uncalibrated difference")
    v = np.roll(u, 1) - np.roll(u, -1)
    r, l = coefficients((u @ words) / 6, b)
    w, z = coefficients((v @ words) / 18, b)
    alpha, beta = r - a * w, -z
    gamma = l + a * beta
    return alpha - 4 * beta / 5 + 2 * (w + gamma / 5), (2 * beta - gamma) / 5


def mul(x, y, d):
    a, b = x
    c, e = y
    return a * c - d * b * e, a * e + b * c


def fourth(x, d):
    a, b = x
    norm = a * a + d * b * b
    if not norm:
        raise ValueError("No phase")
    c, e = mul(x, x, d)
    return mul((c / norm, e / norm), (c / norm, e / norm), d)


def gap(x, y, d):
    return (x[0] - y[0]) ** 2 + d * (x[1] - y[1]) ** 2


def calibrate(read, d, samples, length):
    first, second = samples
    origin = fourth(read(first, first), d)
    right = fourth(read(first, second), d)
    step = mul(right, (origin[0], -origin[1]), d)
    values = [origin, right]
    for _ in range(2, length):
        values.append(mul(values[-1], step, d))
    return step, values


def lookup(read, d, first, values, words, eps=Q(0)):
    measured = fourth(read(first, words), d)
    return [
        i for i, z in enumerate(values, 1) if gap(measured, z, d) <= (32 * eps) ** 2
    ]
