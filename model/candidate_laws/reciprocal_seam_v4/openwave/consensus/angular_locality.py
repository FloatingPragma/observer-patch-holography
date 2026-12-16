"""Cross-check joint locality of the two angular sign conventions."""

import json
from math import asin, pi, sqrt
from pathlib import Path

import numpy as np

from . import screen_return as screen

OUT = Path(__file__).with_suffix(".json")


def circle(u):
    p = abs(u)
    if 2 * p**2 >= 1:
        return 1.0
    return 4 * asin(p / sqrt(1 - p * p)) / pi - 1


def table(q, angles, axis="x"):
    if q <= 0 or q % 4 or angles <= 0:
        raise ValueError("need whole quarter stops and a nonempty ring")
    # Polar axis is the direction of separation. Each direction is a setting.
    u = np.arange(-q, q + 1)[:, None] / q
    v = np.sqrt(1 - u * u)
    phi = 2 * np.pi * (np.arange(angles) + 0.25) / angles
    if axis == "x":
        x, y = u, v * np.cos(phi)
    elif axis == "y":
        x, y = v * np.cos(phi), u
    elif axis == "z":
        x, y = v * np.cos(phi), v * np.sin(phi)
    else:
        raise ValueError(axis)
    fraction = np.mean(np.abs(x) > np.abs(y), axis=1)
    cross = 2 * fraction - 1
    same = np.ones_like(cross)
    return np.array([[same, cross], [cross, same]])


def stops(q):
    k = np.arange(-q, q + 1)
    h = np.arange(q // 4, q // 2 + 1)
    return h[:, None] - k[None, :]


def measure(data, weights):
    q = (weights.shape[-1] - 1) // 2
    lags = stops(q)
    order = screen.ordered(data)
    # Positive and negative sweep order, retaining every release.
    parts = np.sign(lags) * order.imag[abs(lags)]
    parts[[0, -1], :] *= 0.5
    parts[:, [0, -1]] *= 0.5
    return np.einsum("hk,ijk->ij", parts, weights)


def trial(q):
    n = 5 * q
    angles = q**2
    data = screen.apparatus(q + q // 2)
    g = table(q, angles)
    raw = measure(data, g)
    m = float(raw[0, 1])
    return dict(
        sweeps_per_unit=n,
        angular_stops=angles,
        raw=raw.tolist(),
        x_sector=float(np.sum(raw) / 4),
        y_axis=float(measure(data, table(q, angles, "y"))[0, 1]),
        z_axis=float(measure(data, table(q, angles, "z"))[0, 1]),
        phase_erased=float(measure(screen.forget(data), g)[0, 1]),
        quadrature_bound=8 / angles,
        ring_error=float(abs(m - stencil(q))),
    )


def stencil(q):
    def average(k):
        return sum(
            w * circle((k + i) / q) for i, w in ((-1, 0.25), (0, 0.5), (1, 0.25))
        )

    return average(q // 2) - average(q // 4)


def report():
    return dict(
        limit=circle(0.5) - circle(0.25), trials=[trial(q) for q in (16, 32, 64, 128)]
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
