"""Rayleigh and variance, evaluated by integer arithmetic, followed by Temple's bound."""

from fractions import Fraction as F
from math import isqrt
import numpy as np
from scipy.linalg import eigh

from .apparatus import D


def scaled(interval, places):
    k = 10**places
    return [int(k * interval[0] // 1), int(-((-k * interval[1]) // 1))]


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def ratio(a, b):
    assert min(*a, *b) > 0
    return [a[0] / b[1], a[1] / b[0]]


def solve(r, i, den, bulk=False):
    assert np.array_equal(r, r.T) and np.array_equal(i, -i.T) and den >= D
    assert r[0, 2] == i[0, 2] == 0
    # Removing the compact middle leaves the two outer diagonal prices.
    # The complement threshold and coupling follow in PROOF.md.
    cut = F(min(int(r[0, 0]), int(r[2, 2])), den)
    loss = F(1, 8) if bulk else F(1, 10)
    trial = cut - loss
    floor, weight = (F(123, 4), F(1, 2)) if bulk else (F(21), F(1, 4))
    assert loss * (floor - trial) > weight
    # The off-block maps the compact vector to one or two distinct shapes.
    links = r[:3, 3:].astype(object)
    imag = i[:3, 3:].astype(object)
    assert np.array_equal(
        links @ links.T + imag @ imag.T, np.eye(3, dtype=object) * (weight * den**2)
    )
    assert not np.any(links @ imag.T - imag @ links.T)
    op = (r + 1j * i) / den
    _, v = eigh(op, subset_by_index=[0, 0])
    z = v[:, 0]
    z *= np.exp(-1j * np.angle(z[np.argmax(abs(z))]))
    # H times an integral column. No subtraction of two floating energies.
    x = [round(float(a.real) * 10**30) for a in z]
    y = [round(float(a.imag) * 10**30) for a in z]
    u, w = [0] * len(x), [0] * len(x)
    for a, b in zip(*np.nonzero((r != 0) | (i != 0))):
        re, im = int(r[a, b]), int(i[a, b])
        u[a] += re * x[b] - im * y[b]
        w[a] += re * y[b] + im * x[b]
    norm = sum(a * a + b * b for a, b in zip(x, y))
    mean = F(sum(a * c + b * d for a, b, c, d in zip(x, y, u, w)), den * norm)
    variance = F(sum(c * c + d * d for c, d in zip(u, w)), den**2 * norm) - mean * mean
    assert (
        0 <= variance
        and trial > mean
        and abs(mean - float((z.conj() @ op @ z).real)) < 1e-10
    )
    lower = mean - variance / (trial - mean)
    # Bound norm off the ground ray of the rounded trial.
    leakage = variance / (trial - mean) ** 2
    err = isqrt(int(leakage * 10**40)) + 1
    return (
        z,
        [lower, mean],
        dict(
            energy_x1e24=scaled([lower, mean], 24),
            next_at_least=float(trial),
            off_line_x1e20=err,
        ),
    )
