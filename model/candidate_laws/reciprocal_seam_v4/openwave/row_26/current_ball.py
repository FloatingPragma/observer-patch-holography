"""Two untagged preparations of the scalar guide limit, on common clock intervals."""

import json
from math import atanh, ceil, exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

from .strip_limit import partitions
from .field_entropy import entropy_weight
from ..row_28 import guide_current as guide

OUT = Path(__file__).with_suffix(".json")
M0 = 0.5
CAPS = (0.25, 0.375, 0.5)
LIMIT = 8 * pi**2 / 15


def profiles(m, r):
    """Absorb square roots of mixture probabilities into the six columns."""
    t = m - M0
    p = t**2 + np.dot(r, r) / 3
    return np.r_[t, np.asarray(r) / sqrt(3), (1 - p) / 2, (1 + p) / 2]


def mesh(m, r, n):
    """Guide commutator against the antiderivatives, on six balanced directions."""
    normal = np.vstack([np.eye(3), -np.eye(3)])
    at = m - M0 - normal @ r
    k = np.arange(-4, 5)
    w = guide.ordered(guide.tapes(4))[abs(k)]
    comm = -2 * np.sign(k) * w.imag
    z = at[:, None] + k / n
    primitive = np.stack(
        [
            z**2 / 2,
            *[-sqrt(3) * u[:, None] * z**2 / 2 for u in normal.T],
            (z - z**3 / 3) / 2,
            (z + z**3 / 3) / 2,
        ]
    )
    return n / 2 * (primitive @ comm).mean(axis=1)


def cap(a):
    q = sqrt(1 - a**2)
    centre, radius = M0 / q, M0 * a / q

    def flux(x):
        z = sqrt(1 - x**2)
        pressure = M0**4 * (3 + x**2) / (3 * z**6)
        return 8 * pi**2 * x**2 * (z - q) * pressure / (a * z)

    return dict(
        centre=centre,
        radius=radius,
        tips=[M0 * exp(s * atanh(a)) for s in (-1, 1)],
        static_stress=quad(flux, 0, a)[0],
        flat_stress=LIMIT * radius**4,
        constant_control_rim=4 * pi**2 * radius**2 / 3,
    )


def mode_data(level, order=12):
    """Bin weights, reference means, signed slopes and overflow thresholds."""
    edges = partitions(level)
    y, w = leggauss(order)
    dx = np.diff(edges)[:, None] / 2
    x = edges[:-1, None] + dx * (1 + y)
    weights = w * dx * 4 * pi**2 * x / np.sinh(pi * x) ** 2
    mass = weights.sum(axis=1)

    def mean(v):
        return (v * weights).sum(axis=1) / mass

    thermal = mean(1 / np.expm1(2 * pi * x))
    mono = mass * (mean(x) ** 2 + (2 * mean(x**2) - 1) / 3)
    dipole = mass * mean(np.sqrt(1 + x**2)) ** 2 / 3
    stop = 1 + np.ceil(3 * level / (2 * pi * edges[:-1]))
    return mass, thermal, mono, dipole, stop


def counts(level, order=12):
    """Entropy slopes in nats per flat R^4, or per R^2 on the constant control."""
    mass, thermal, mono, dipole, stop = mode_data(level, order)
    score = entropy_weight(thermal, stop)
    return dict(
        modes=4 * len(stop),
        max_count=int(stop.max()),
        clock_only=float(score @ mono),
        three_gradients=float(score @ dipole),
        joint=float(score @ (mono + dipole)),
        binary=float(entropy_weight(thermal, 1) @ (mono + dipole)),
        constant_control=float(score @ mass),
    )


def floor(level):
    """Analytic lower bound on the retained fraction. No quadrature input."""
    d = 2.0**-level
    lam = 2 * pi
    # Integral of x^4 exp(−λx) beyond level.
    integral = 1 / lam
    for j in range(1, 5):
        integral = (level**j + j * integral) / lam
    low = 16 * pi * d**3 / 3
    high = 64 * pi**3 * exp(-lam * level) * integral / (1 - exp(-lam * level)) ** 2
    tail = exp(-3 * level) * (1 + (1 + ceil(3 * level / (lam * d))) * (1 + lam * level))
    return (1 - (low + high) / LIMIT) * (1 - d**2 / 6) * (1 - tail) / (1 + d)


def report():
    data = dict(
        scope="Effective conformal scalar, untagged sign and profile. L=1.",
        centre=M0,
        caps={str(a): cap(a) for a in CAPS},
        levels={str(j): {**counts(j), "fraction_floor": floor(j)} for j in (4, 6, 8)},
        limit=LIMIT,
        constant_limit=4 * pi**2 / 3,
        mesh_error={},
    )
    m, r = 0.6, [0.125, -0.0625, 0.03125]
    for n in (128, 256):
        data["mesh_error"][str(n)] = float(max(abs(mesh(m, r, n) - profiles(m, r))))
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
