"""Quadratic separation moment of a signed strain comparison on colour guides."""

import json
from math import factorial, pi
from pathlib import Path

import numpy as np

from . import shear_gain as sg

OUT = Path(__file__).with_suffix(".json")
D = 1 / 8


def receiver(t, j):
    """Derivative of t^(j+1)/(j+1)! with a smooth compact plateau."""
    u = 16 * abs(t) - 4
    w = np.ones_like(t)
    dw = np.zeros_like(t)
    w[u >= 1] = 0
    mid = (u > 0) & (u < 1)
    v = u[mid]
    a, b = np.exp(-1 / v), np.exp(-1 / (1 - v))
    w[mid] = b / (a + b)
    dw[mid] = (
        -16 * np.sign(t[mid]) * a * b * (1 / v**2 + 1 / (1 - v) ** 2) / (a + b) ** 2
    )
    return t**j / factorial(j) * (w + t * dw / (j + 1))


def timing(n, rate=sg.guide.RATE):
    t = np.arange(n + 1) / n - 0.5
    source = np.array([4 * sg.weights(0.5 + 4 * u)[0] for u in t])
    w = sg.guide.ordered(sg.guide.tapes(n, rate)).imag
    k = np.subtract.outer(np.arange(n + 1), np.arange(n + 1))
    taps = source @ (np.sign(k) * w[abs(k)]) / (2 * pi)
    return t, taps, float(source @ t / (2 * pi * n))


def panel(t, taps, axis):
    dirs = sg.vertices()
    z = axis / np.linalg.norm(axis)
    x = np.cross(z, [1, 0, 0])
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    arms = [
        (np.outer(x, x) - np.outer(y, y)) / 2,
        (np.outer(x, z) + np.outer(z, x)) / 2,
    ]
    overlaps = np.array([np.diag(sg.overlap([n], arms)) for n in dirs])
    weights = np.column_stack((overlaps, np.full(len(dirs), 1 / 5))) / len(dirs)
    ref = (taps @ receiver(t, 2)) * weights.sum(axis=0)
    base = (taps @ receiver(t, 4)) * weights.sum(axis=0)
    shifted = receiver(t + D * (dirs @ z)[:, None], 4) @ taps
    moved = shifted @ weights
    if np.any(abs(ref) < 1e-12):
        raise ValueError("silent clock reference")
    return np.stack([ref, base, moved, 2 * (moved - base) / (D**2 * ref)])


def report():
    data = []
    for n in (32, 64, 128):
        t, taps, factor = timing(n)
        a = panel(t, taps, sg.vertices()[0])
        b = panel(t, taps, np.ones(3))
        data.append(
            dict(
                sweeps=n,
                scalar_calibration=round(factor, 13),
                vertex=a.round(13).tolist(),
                face=b.round(13).tolist(),
                combined=((5 * a[-1] + 9 * b[-1]) / 14).round(12).tolist(),
            )
        )
    return dict(
        scope="Calculated colour returns. Supplied directions, delays and tensor weights.",
        columns=["plus", "inclined", "scalar_copy"],
        rows=["reference", "coincident", "displaced", "normalized_change"],
        offset=D,
        trials=data,
        physical_strain=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
