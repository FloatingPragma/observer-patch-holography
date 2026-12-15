"""Untagged electric plateau in six central Maxwell components, before counting."""

import json
from math import log1p, pi, sinh
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from .field_entropy import h2

OUT = Path(__file__).with_suffix(".json")
K = 4 * pi**2 / 15


def partitions(level):
    """Refine every old bin, add one octave near zero and one high unit."""
    grid = np.arange(2**level) / 2**level
    lower = np.concatenate([(1 + grid) * 2.0**-j for j in range(level, 0, -1)])
    upper = (np.arange(1, level)[:, None] + grid).ravel()
    return np.r_[lower, upper, float(level)]


def coefficients(level, order=16):
    """Dimensionless modular slope and chi-square argument at a finite cutoff."""
    edges = partitions(level)
    y, w = leggauss(order)
    dx = np.diff(edges)[:, None] / 2
    x = edges[:-1, None] + dx * (1 + y)
    weight = w * dx * h2(x)
    m = weight.sum(axis=1)
    n = (weight / np.expm1(2 * pi * x)).sum(axis=1) / m
    beta = np.log1p(1 / n)
    return float(m @ beta), float(m @ (2 * np.sinh(beta)))


def error(cost, coupling, u):
    """Upper bound for D_mix/u with u=R^4 A^2, stable at tiny u."""
    return K - cost + log1p(2 * sinh(u * coupling / 2) ** 2 / 3) / u


def report():
    series = {}
    for level in [2, 4, 6, 8]:
        cost, coupling = coefficients(level)
        series[level] = {
            "modes_per_component": len(partitions(level)) - 1,
            "single_arm_cost_per_u": round(cost, 10),
            "chi_square_argument_per_u": round(coupling, 6),
            "mixture_bound_per_u": {
                str(u): round(error(cost, coupling, u), 9) for u in [1e-9, 1e-12]
            },
        }
    return {
        "scope": "prepared Maxwell strip before counting, dimensionless u = R^4 A^2",
        "limit_per_u": round(K, 12),
        "quadrature_estimates": series,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
