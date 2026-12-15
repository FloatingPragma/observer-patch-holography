"""Neutral dispersive comparison and conditional single-clock predictions."""

import json
from math import acos, atanh, cos, pi, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ...dynamics import Sector
from ..row_27.cone_ray import Q, W, signals

OUT = Path(__file__).with_suffix(".json")
FREQ = (0.2, 0.62, 0.43)
GATE = 0.325


def slowness(y):
    return sqrt((1 + 1 / cos(y)) / 2)


def sensitivity(y):
    return y * tan(y / 2) / (2 * cos(y))


def rates(omega, sign):
    """One colour-3 tag on the same alternating path as the signed pulse."""
    links = [(j, j + 1) for start in (0, 1) for j in range(start, 9, 2)]
    s = Sector(links, dict.fromkeys(range(10), 1) | {0: 3}, [0] * 9)
    ix = np.argsort([w.index(3) for w in s.words])
    k = sign * acos(2 * cos(omega) - 1)
    phases = np.exp(1j * (pi + k) * np.arange(-2, 3)) / sqrt(5)

    def stop(ray, n):
        a = np.zeros(10, complex)
        a[ix] = np.kron(phases, ray)
        return s.evolve(n, a)[ix].reshape(5, 2)

    rays = (*np.eye(2), np.array([1, 1]) / sqrt(2), np.array([1, 1j]) / sqrt(2))
    a, b = stop(rays[0], 2)[2:4]
    fringes = [float(np.vdot(t, t).real / 2) for t in (a - b, a + 1j * b)]
    means = [
        float(abs(np.vdot(ray, stop(ray, 2)[2])) ** 2) for ray in (rays[0], *rays[2:])
    ]
    step = np.column_stack([stop(ray, 2)[2] for ray in rays[:2]]) * sqrt(5)
    vals, vecs = np.linalg.eig(1j * step)
    mode = vecs[:, np.argmin(sign * vals.imag)]
    clicks = [float(abs(stop(mode, t)[2, 0]) ** 2) for t in (1, 2)]
    return dict(omega=omega, sign=sign, fringes=fringes, returns=means, clicks=clicks)


def forecast(r, omega):
    """At a fixed signed radar address. Timing shifts before scaling by T."""
    a, b = sorted((W, r))

    def weight(y):
        h = 1 - y * y
        f = omega * Q / sqrt(h)
        return slowness(f) / h

    def delta(y):
        f = omega * Q / sqrt(1 - y * y)
        return -weight(y) * sensitivity(f) * signals(y)[1]

    trip = abs(atanh(r) - atanh(W)) + quad(weight, a, b)[0]
    shift = quad(delta, a, b)[0]
    return dict(
        address=r,
        omega=omega,
        trip=trip,
        blank=1 - trip / GATE,
        yes_slope_per_T=-shift / GATE,
    )


def report():
    return dict(
        scope="Two-write neutral calibration on prepared v4 paths. Shell readings are forecasts.",
        readings=[rates(z, j) for z in FREQ for j in (1, -1)],
        forecasts=[forecast(y, z) for y in (0.25, 0.5) for z in FREQ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
