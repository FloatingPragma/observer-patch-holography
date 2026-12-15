"""First change of a vacuum-calibrated modular rate on two field preparations."""

from dataclasses import dataclass
from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import current_ball as scalar, strip_limit as light
from .field_entropy import entropy_weight, h2

OUT = Path(__file__).with_suffix(".json")
BAND = (0.25, 0.5)


@dataclass(frozen=True)
class Modes:
    n: np.ndarray
    scalar_part: np.ndarray
    gradients: np.ndarray
    mass: np.ndarray
    x: np.ndarray
    x2: np.ndarray
    light_n: np.ndarray
    light_part: np.ndarray


def modes(edges, order=16):
    """Projected displacements per R^4. The constant scalar control uses R^2."""
    y, w = leggauss(order)
    width = np.diff(edges)[:, None] / 2
    freq = edges[:-1, None] + width * (1 + y)
    weight = width * w * 4 * pi * pi * freq / np.sinh(pi * freq) ** 2
    total = weight.sum(axis=1)

    def mean(f):
        return (weight * f).sum(axis=1) / total

    pop = 1 / np.expm1(2 * pi * freq)
    x = mean(freq)
    x2 = mean(freq**2)
    a = total * (x * x + (2 * x2 - 1) / 3)
    b = total * mean(np.sqrt(1 + freq**2)) ** 2 / 3
    em = width * w * h2(freq)
    return Modes(
        mean(pop),
        a,
        b,
        total,
        x,
        x2,
        (em * pop).sum(axis=1) / em.sum(axis=1),
        em.sum(axis=1),
    )


def variance(n, cap):
    """Variance of minus log of each recorded word, retaining the overflow."""
    beta = np.log1p(1 / n)
    h = np.log1p(n) + n * beta
    tail = np.exp(-cap * beta)
    return (1 - tail) * (
        beta**2 * n * (1 + n) + tail * h * h
    ) - 2 * tail * cap * beta * h


def norm2(n, cap, change):
    return float(
        np.sum(change**2 * (-np.expm1(-cap * np.log1p(1 / n))) / (n * (1 + n)))
    )


def comparison(level, order=16):
    edges = light.partitions(level)
    cap = 1 + np.ceil(3 * level / (2 * pi * edges[:-1]))
    p = modes(edges, order)
    sc = 4 * float(variance(p.n, cap).sum())
    em = 6 * float(variance(p.light_n, cap).sum())
    c = sc + em
    a = entropy_weight(p.n, cap)
    b = entropy_weight(p.light_n, cap)
    scalar_s = float(a @ (p.scalar_part + p.gradients))
    light_s = float(b @ p.light_part)
    signal = norm2(p.n, cap, p.scalar_part) + 3 * norm2(p.n, cap, p.gradients / 3)
    f = 1 - scalar_s**2 / (c * signal)
    # A single common vacuum. Only one sector is displaced in each trial.
    return dict(
        modes=10 * len(cap),
        max_count=int(max(cap)),
        scalar_capacity=sc,
        maxwell_capacity=em,
        capacity=c,
        scalar_nats=scalar_s,
        maxwell_nats=light_s,
        constant_nats=float(a @ p.mass),
        scalar_clock_m4=-scalar_s / (16 * c),
        maxwell_clock_m4=-light_s / (16 * c),
        scalar_residual_power=f,
        scalar_kappa=30 * scalar_s / (16 * c),
        maxwell_kappa=30 * 2 * light_s / (16 * c),
        same_coupling_ratio=2 * light_s / scalar_s,
        scalar_only_kappa=30 * scalar_s / (16 * sc),
    )


def pilots(p, m):
    """Power in the central scalar and one spatial derivative on each launch."""
    r = m / 2
    d = 1.5 * m - scalar.M0
    base = r * r * p.mass
    linear = d + 1j * r * p.x
    square = d * d + 2j * d * r * p.x + r * r * (1 - 2 * p.x2) / 3
    return (
        np.array(
            [
                5 * base * abs(linear) ** 2,
                0 * base,
                0 * base,
                0 * base,
                5 * base * abs(1 - square) ** 2 / 4,
            ]
        ),
        np.array([base * abs(1 + square) ** 2 / 4]),
        np.array([0 * base, 5 * r**4 * p.gradients / 3, 0 * base, 0 * base, 0 * base]),
        np.array([0 * base]),
    )


def first_pair(powers, n, t):
    """Terminal zero, one, overflow probabilities of an unlabelled mixture."""
    d = t * powers
    z = np.exp(-d / (1 + n)) / (1 + n)
    one = z * (n / (1 + n) + d / (1 + n) ** 2)
    return np.array([z.mean(axis=0), one.mean(axis=0), 1 - (z + one).mean(axis=0)])


def two_gaps(m, t=1 / 64, order=32):
    p = modes(np.array(BAND), order)
    n = float(p.n[0])
    beta = np.log1p(1 / n)
    arms = pilots(p, m)
    result = {}
    for name, start in [("scalar", 0), ("one_gradient", 2)]:
        a, b = arms[start : start + 2]
        rates = np.stack([first_pair(k, n, t)[:, 0] for k in (a, b)])
        slope = (np.log(rates[:, 0] / rates[:, 1]) @ np.array([1.0, -1.0])) / (t * beta)
        tangent = -float(a.mean() - b.mean()) / (n * (1 + n) * beta)
        result[name] = dict(
            rates=rates.tolist(),
            finite=float(slope),
            tangent=tangent,
            tangent_per_m4=tangent / m**4,
        )
    return result


def report():
    return dict(
        scope="Effective scalar and Maxwell detectors, de Sitter vacuum supplied, L=1",
        vacuum_duration="log 2",
        aperture=["m", "2m"],
        band=list(BAND),
        trial_strength=1 / 64,
        preparations={
            p.OUT.name: sha256(p.OUT.read_bytes()).hexdigest() for p in (scalar, light)
        },
        phases={str(m): two_gaps(m) for m in (0.2, 0.25, 0.4)},
        levels={str(j): comparison(j) for j in (2, 4, 6, 8)},
        observed_proper_time=None,
        measured_Newton_constant=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
