"""Finite number records of the central Maxwell strip. No entropy fit."""

import json
from math import ceil, factorial, pi, sinh
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import sky_pair as pair

OUT = Path(__file__).with_suffix(".json")
LOW = 1 / 512


def edges():
    """Sixteen bins per octave, then a fixed maximum width."""
    x = LOW
    while x < 4:
        step = min(1, 2 ** int(np.floor(np.log2(x)))) / 16
        yield x, x + step, 1 + ceil(24 / (2 * pi * x))
        x += step


def h2(x):
    return (2 * pi**2 / 3) * x * (1 + x**2) / np.sinh(pi * x) ** 2


def packet(x, ell, band):
    """Transform of the packet divided by the constant-field response."""
    a, b = band
    prev, curr = np.zeros_like(x), np.ones_like(x)
    out = np.zeros_like(x)
    for m in range(30):
        mu = 3 * (b ** (m + 3) - a ** (m + 3)) / ((m + 3) * (b**3 - a**3))
        out += curr * mu * ell**m / factorial(m)
        prev, curr = curr, (2 * x * curr - m * prev) / (m + 4)
    return out


def entropy_weight(n, cap):
    """First derivative of entropy of min(N, cap) wrt mean of geometric N."""
    beta = np.log1p(1 / n)
    tail = np.exp(-beta * cap)
    entropy = n * beta + np.log1p(n)
    return beta * (1 - tail) - cap * tail * entropy / (n * (1 + n))


def detector(ell, order=12):
    """Dimensionless response per tau * ell**4 for one nonzero component."""
    lo, hi, cap = np.array(list(edges())).T
    y, w = leggauss(order)
    dx = (hi - lo)[:, None] / 2
    x = lo[:, None] + dx * (1 + y)
    wt = h2(x) * w * dx
    mass = wt.sum(axis=1)

    def average(f):
        return (wt * f).sum(axis=1) / mass

    n = average(1 / np.expm1(2 * pi * x))
    beta = np.log1p(1 / n)
    a, b = [average(packet(x, ell, band)) for band in pair.BANDS]
    c, d = [average(packet(-x, ell, band)) for band in pair.BANDS]
    dn = mass * (a * d + b * c)
    return {
        "oscillators": float(beta @ dn),
        "finite": float(entropy_weight(n, cap) @ dn),
        "occupied_or_empty": float(entropy_weight(n, 1) @ dn),
    }


def motion_bound(x, ell):
    """Bound the symmetrized product minus one on a bin ending at x."""
    prev, curr = 0, 1
    scale = []
    for m in range(20):
        scale.append(curr / factorial(m))
        prev, curr = curr, (2 * x * curr + m * prev) / (m + 4)
    terms = np.convolve(
        [v * (2 * ell) ** i for i, v in enumerate(scale)],
        [v * (3 * ell) ** i for i, v in enumerate(scale)],
    )
    # For total degree >=20, use |R_m|<=2**m and the exponential series.
    return sum(terms[2:20:2]) + 2 * (10 * ell) ** 20 / factorial(20)


def bound(ell):
    """Analytic bounds in units of the constant-field response."""
    terms = []
    motion = 0
    for a, b, cap in edges():
        ratio = sinh(pi * b) / sinh(pi * a)
        spread = pi * (b - a) ** 2 * ratio**2 / (4 * a * np.tanh(pi * a))
        overflow = np.exp(-2 * pi * a * (cap - 1)) * (1 + cap * (1 + 1 / (2 * pi * a)))
        terms.append(spread + overflow)
        mass_bound = 5 * pi * b**2 * (1 + b**2) / sinh(pi * a) ** 2
        motion += mass_bound * (b - a) * motion_bound(b, ell)
    return {
        "frequency_spread_and_overflow": float(max(terms)),
        "packet": float(motion),
        "low": 5 / pi * LOW * (1 + LOW**2),
        "high": 1e-6,
    }


def receipt():
    tau = 2 * np.prod([pair.amplitude(band, 0) for band in pair.BANDS])
    return {
        "scope": "prepared Maxwell field, centred temporal strip, two components",
        "bins_per_component": len(list(edges())),
        "largest_overflow_threshold": max(c for a, b, c in edges()),
        "relative_to_leading_ball": {
            str(ell): {
                "ratios": {
                    k: round(v / (8 * pi**2 / 15), 10) for k, v in detector(ell).items()
                },
                "absolute_error_bounds": {
                    k: round(v, 9) for k, v in bound(ell).items()
                },
                "crossed_nats": round(tau * ell**4 * detector(ell)["finite"], 14),
            }
            for ell in (0, 1 / 8, 1 / 4)
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
