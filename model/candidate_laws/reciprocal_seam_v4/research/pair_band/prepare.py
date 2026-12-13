"""Deterministic coherent preparation by vacancy ties and local load phases."""

from collections import Counter
from cmath import phase
from math import pi, sqrt

import numpy as np

from .meter import single_gate, vector


def shift(j, k, angle):
    """Relative phase, with no effect on two occupied seats."""
    yield (j, -angle / 2)
    yield (k, angle / 2)


def turn(j, k, theta, phi):
    """On |10>,|01> the first column is (cos θ, exp(iφ) sin θ)."""
    assert abs(k - j) == 1
    edge = min(j, k)
    yield from shift(j, k, -phi)
    yield from [(edge, None)] * 3
    yield from shift(j, k, 2 * theta)
    yield (edge, None)
    yield from shift(j, k, phi)


def both(left, right):
    """Sign −1 exactly when both named seats are occupied."""
    left, right = sorted((left, right))
    assert left < right
    for k in range(left, right - 1):
        yield (k, None)
        yield (k, None)
    for _ in range(2):
        yield (right - 1, pi)
        yield (right - 1, None)
    yield (right - 1, pi / 2)
    yield (right, pi / 2)
    for k in reversed(range(left, right - 1)):
        yield (k, None)
        yield (k, None)


def roll(row, control=None):
    """Peel off the required amplitudes, carrying the rest one site further."""
    row = list(row)
    for i, ((j, c), (k, d)) in enumerate(zip(row, row[1:])):
        tail = sqrt(sum(abs(w) ** 2 for _, w in row[i + 1 :]))
        if not tail:
            break
        theta = np.arctan2(tail, abs(c))
        phi = phase(d) - phase(c)
        if control is None:
            # |j,j+1> and |j+1,j+2> reduce to one controlled adjacent rotation.
            yield from [(k, None)] * 2
            yield from conditional(j, k, k + 1, theta, phi)
            yield from [(k, None)] * 2
        else:
            yield from conditional(j, k, control, theta, phi)


def conditional(j, k, control, theta, phi):
    yield from turn(j, k, theta / 2, phi)
    yield from both(control, k)
    yield from turn(j, k, -theta / 2, phi)
    yield from both(control, k)


def circuit(weights):
    """Start with seats 0 and 1 occupied."""
    n = max(y for _, y in weights) + 1
    v = vector(weights, n, 0)
    first = [
        (j, np.linalg.norm(v[j]) * np.exp(1j * phase(v[j, j + 1])))
        for j in range(n - 1)
    ]
    yield (0, phase(first[0][1]))
    yield from roll(first)
    for j, c in first:
        if abs(c) > 0:
            yield from roll(((k, v[j, k]) for k in range(j + 1, n)), j)


def execute(v, ops):
    counts = Counter()
    for j, angle in ops:
        if angle is None:
            v = single_gate(v, j)
            counts["ties"] += 1
        elif angle:
            z = np.exp(1j * angle)
            v[j, j + 1 :] *= z
            v[:j, j] *= z
            counts["load_phases"] += 1
    return v, dict(counts)


def prepare(weights):
    n = max(y for _, y in weights) + 1
    out, counts = execute(vector({(0, 1): 1}, n, 0), circuit(weights))
    error = np.linalg.norm(out - vector(weights, n, 0))
    if error > 1e-10:
        raise ArithmeticError(f"Preparation residual {error}")
    return counts
