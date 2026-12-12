"""Construct the finite booking blocks without materializing the battery."""

from itertools import product
from math import exp, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm, polar


def sine(index, margin, width):
    """Amplitude on one finite ladder, extended by zero."""
    j = index - margin
    return sqrt(2 / width) * sin(pi * j / width) if 0 < j < width else 0.0


def column_energy(gradient_steps, frequencies, n):
    """Formal translation vector. frequencies contains floor(d * quantum)."""
    return (
        gradient_steps + sum(x * y for x, y in zip(frequencies, n, strict=True)),
        *n,
    )


def output_index(battery, before, after):
    """Keep the total formal index exactly unchanged."""
    return tuple(b + x - y for b, x, y in zip(battery, before, after, strict=True))


def block(alpha, last):
    """One bright direction, fixed spectator count. The lowering acts first."""
    a = np.diag(np.sqrt(np.arange(1, last + 1)), 1)
    projected = (
        exp(-(abs(alpha) ** 2) / 2) * expm(alpha * a.T) @ expm(-np.conj(alpha) * a)
    )
    unitary, _ = polar(projected)
    return projected, unitary


def finite_example(d, frequency, gradients, cut, width, alpha):
    """Single-mode ladder, two material words, explicit finite energy sectors.

    Return the basis and a list of (incoming indices, outgoing indices, V).
    These disjoint swaps use V in the forward direction and V† in reverse.
    The complement is fixed. Bright powers need no spectator rotation here.
    """
    step = int(d * frequency)
    labels = [
        [column_energy(g, [step], [j]) for j in range(cut + 1)] for g in gradients
    ]
    margin = max(x[0] for row in labels for x in row)
    basis = list(
        product(
            range(2),
            range(cut + 1),
            range(width * d + 2 * margin + 1),
            range(width + 2 * cut + 1),
        )
    )
    lookup = {v: i for i, v in enumerate(basis)}
    _, V = block(alpha, cut)
    pieces = []
    for t, k in product(
        range(margin, width * d + 2 * margin + 1), range(cut, width + 2 * cut + 1)
    ):
        left, right = [
            [lookup[tag, n, t - x, k - y] for n, (x, y) in enumerate(row)]
            for tag, row in enumerate(labels)
        ]
        pieces.append((left, right, V))
    return basis, pieces
