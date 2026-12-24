"""Directional response on the measured triangular plane and a local bearing reader."""

from functools import lru_cache
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt
from typing import NamedTuple

import numpy as np

from .ranging import parse

STEPS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
ORDERS = tuple(permutations(range(3)))
CHARACTERS = ((1, 0), (0, 1), (1, 1))


def filtered(lanes):
    """Filter consecutive samples at a single parity, before summing the lanes."""
    x = np.asarray(lanes, dtype=object)
    return x[4:] - 12 * x[3:-1] + 70 * x[2:-2] - 972 * x[1:-3] + 6561 * x[:-4]


def frame(offset, order):
    """Assign each pair of adjacent directions to a recorded lane."""
    return tuple((2 * i + offset) % 6 for i in order)


def bearing(lanes, starts):
    """Infer a displacement in the calibrated two-axis basis without a dictionary."""
    z = filtered(lanes)
    t = next((k for k, y in enumerate(z) if any(y)), None)
    if not t or t + 2 >= len(z):
        return None
    scale = sum(z[t])
    if not scale:
        return None
    obs = parse(Q(sum(z[t + 1]), scale), Q(sum(z[t + 2]), scale))
    if obs is None or obs.front < 3:
        return None
    n = obs.front
    p = n * n - obs.squared
    a = (n + isqrt(n * n - 4 * p)) // 2
    b = n - a
    answers = set()
    for i, (dx, dy) in enumerate(STEPS):
        ex, ey = STEPS[(i + 1) % 6]
        for u, v in {(a, b), (b, a)}:
            fractions = []
            for j in starts:
                pair = (j, (j + 1) % 6)
                fractions.append(u * int(i in pair) + v * int((i + 1) % 6 in pair))
            if any(n * w != scale * c for w, c in zip(z[t], fractions)):
                continue
            if n in fractions:
                lane = fractions.index(n)
                k = starts[lane]
                left = starts.index((k + 2) % 6)
                right = starts.index((k - 2) % 6)
                first = u * int(i == k) + v * int((i + 1) % 6 == k)
                second = n - first
                delta = 16 * (Q(first, second + 1) - Q(second, first + 1))
                if z[t + 2, left] - z[t + 2, right] != delta * scale:
                    continue
            answers.add((u * dx + v * ex, u * dy + v * ey))
    return next(iter(answers)) if len(answers) == 1 else None


@lru_cache(maxsize=1)
def denominator():
    """Coefficients of the reciprocal of the scalar denominator through degree 15."""
    series = [{(0, 0): 1}]
    for n in range(1, 16):
        row = {}
        for lag, factor in ((1, 12), (2, -102), (3, 972), (4, -6561)):
            if n >= lag:
                for pos, value in series[n - lag].items():
                    row[pos] = row.get(pos, 0) + factor * value
        if n >= 2:
            for (x, y), value in series[n - 2].items():
                for a, b in STEPS:
                    pos = x + a, y + b
                    row[pos] = row.get(pos, 0) - 16 * value
        series.append(row)
    return series


@lru_cache(maxsize=256)
def shapes(delta):
    """Columns for all six possible first directions of a lane, in the alternating frame."""
    series = denominator()
    x, y = delta
    raw = []
    for t in range(1, len(series)):
        base = sum(
            q * series[t - l].get(delta, 0)
            for l, q in enumerate((1, -9, 51, -243))
            if l <= t
        )
        outer = [
            series[t - 2].get((x - a, y - b), 0) if t >= 2 else 0 for a, b in STEPS
        ]
        raw.append(
            [
                base + 16 * sum(outer) - 24 * (outer[i] + outer[(i + 1) % 6])
                for i in range(6)
            ]
        )
    return filtered(raw)


def difference(source, target):
    return tuple(int(a - b) for a, b in zip(source, target, strict=True))


class Setting(NamedTuple):
    character: tuple
    starts: tuple

    def predict(self, delta):
        sign = (-1) ** sum(a * b for a, b in zip(self.character, delta))
        return sign * shapes(delta)[:, self.starts]


def axes(distances):
    """Use only the reconstructed squared distances in shuffled station order."""
    (o,) = np.flatnonzero((distances == 9).sum(axis=1) == 6)
    i, j = next(
        (i, j)
        for i in np.flatnonzero(distances[o] == 9)
        for j in np.flatnonzero(distances[o] == 9)
        if distances[i, j] == 9
    )
    # Choose the two adjacent radius-three axes as three times the basis vectors.
    p = distances[o] + 9 - distances[i]
    q = distances[o] + 9 - distances[j]
    coords = np.stack([2 * p - q, 2 * q - p], axis=1)
    if (coords % 9).any():
        raise ValueError("Nonintegral registration")
    coords = coords // 9
    x, y = coords.T
    a, b = np.subtract.outer(x, x), np.subtract.outer(y, y)
    if not np.array_equal(a * a + a * b + b * b, distances):
        raise ValueError("Inconsistent distances")
    return coords, tuple(map(int, (o, i, j)))


def calibrate(coords, anchors):
    """Keep local settings extendible to the entire patch. Never break ties."""
    cases = [set() for _ in coords]
    shared = []
    for offset, character in product((0, 1), CHARACTERS):
        options = [Setting(character, frame(offset, order)) for order in ORDERS]
        fits = []
        for j, target in enumerate(coords):
            fits.append(
                {
                    s
                    for s in options
                    if all(
                        np.array_equal(
                            s.predict(difference(coords[i], target)), data[j]
                        )
                        for i, data in anchors.items()
                    )
                }
            )
        if all(fits):
            shared.append([offset, list(character)])
            for local, sol in zip(cases, fits):
                local.update(sol)
    return cases, shared
