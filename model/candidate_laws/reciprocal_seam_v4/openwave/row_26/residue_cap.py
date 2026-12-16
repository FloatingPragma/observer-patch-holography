"""Two modular number widths separate stress and edge on a tilted cap."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import tilted_cap as tilted
from .strip_limit import partitions

OUT = Path(__file__).with_suffix(".json")


def detector(level):
    """Return four integral coefficients, summing each possible residue."""
    edges = partitions(level)
    t, weights = np.polynomial.legendre.leggauss(12)
    dx = np.diff(edges)[:, None] / 2
    x = edges[:-1, None] + dx * (1 + t)
    weight = dx * weights * 4 * pi**2 * x / np.sinh(pi * x) ** 2
    mass = weight.sum(axis=1)

    def mean(u):
        return (u * weight).sum(axis=1) / mass

    n = mean(1 / np.expm1(2 * pi * x))
    basis = np.array(
        [
            mass,
            mass * mean(x) ** 2,
            mass * (1 - 2 * mean(x * x)) / 3,
            mass * mean(np.sqrt(1 + x * x)) ** 2 / 3,
        ]
    )
    rates = []
    for m in (2, 4, 8):
        bins = np.arange(m)
        counts = (n[:, None] / (1 + n[:, None])) ** bins
        counts /= counts.sum(axis=1)[:, None]
        variance = (counts * (bins - (counts @ bins)[:, None]) ** 2).sum(axis=1)
        rates.append(basis @ (np.log1p(1 / n) * variance / (n * (1 + n))))
    return np.array(rates)


def decode(y):
    two, four, eight = y
    return dict(
        bulk=32 * (3 * two - 2 * four) / 21,
        rim=16 * four / 3 - 6 * two,
        held_error=eight - (13 * four / 8 - 11 * two / 16),
    )


def profile(domain):
    """Coefficients of the half x minus y response in the central modes."""
    if not domain["in_plateau"]:
        raise ValueError("tips outside preparation")
    r, m = domain["flat_radius"], domain["flat_centre"]
    o, w = domain["offset"], domain["flat_speed"]
    gamma = 1 / sqrt(1 - w * w)
    return np.array(
        [
            r * r * o * o * m,
            r**4 * 2 * o * w * gamma**2,
            r**4 * m * (w * gamma) ** 2,
            r**4 * 2 * o * w * gamma**2,
        ]
    )


def report():
    calibration = json.loads(tilted.h.OUT.read_bytes())
    domain = tilted.cap(calibration, 1 / 8, 3 / 5)
    rates = []
    for level in (4, 6, 8):
        y = detector(level) @ profile(domain)
        rates.append(dict(level=level, residues=y.tolist(), **decode(y)))
    control = 4 * pi**2 / 3, -16 * pi**2 / 15, 16 * pi**2 / 21
    quadratic = [
        sum(k * (1 - m ** (-n)) / 9 for k, n in zip(control, (1, 3, 5), strict=True))
        for m in (2, 4, 8)
    ]
    return dict(
        manifest=calibration["manifest_sha256"],
        half_difference=rates,
        quadratic_per_radius6=dict(residues=quadratic, **decode(quadratic)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
