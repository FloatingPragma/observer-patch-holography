"""Infer the local improved stress from two count entropies on shrinking balls."""

import json
from math import pi
from pathlib import Path

import numpy as np
from ..row_26 import diamond_frames as frames

OUT = Path(__file__).with_suffix(".json")
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
# Null covectors. All directions are in the supplied flat chart.
COVECTORS = (
    np.array([[1, -1, 0, 0], [1, 0, -1, 0], [1, 0, 0, -1], [1, 0.6, 0.8, 0]])
    * np.array([0.5, 1.0, 2.0, 1.5])[:, None]
)
COS = np.array([1.0, 0.3, -0.5, -0.2])
SIN = np.array([0.2, 0.4, -0.1, 0.3])
RADII = 2.0 ** -np.arange(3, 9)
COEFFICIENT = 8 * pi**2 / 15
OBS = np.array([*frames.FRAMES, frames.REVERSE], float)
DESIGN = np.array(frames.design(frames.FRAMES), float)
HELD = np.array(frames.design([frames.REVERSE]), float)[0]


def local_rows(u):
    """Orthogonal triad with the registered observer as its time axis."""
    v = u[1:]
    matrix = np.eye(4)
    matrix[0] = matrix[:, 0] = u
    matrix[1:, 1:] += np.outer(v, v) / (1 + u[0])
    return COVECTORS @ matrix


def slopes(rows, radius, width=384, steps=8192):
    """Continuous-bin limit via the Fourier transform of the clock records."""
    ds = width / steps
    s = ds * (np.arange(steps) - steps // 2)
    h = 0.5 / np.cosh(s / 2) ** 2
    t = radius * np.tanh(s / 2)
    wave = rows[:, 0, None] * t
    c, y = np.cos(wave), np.sin(wave)
    f = COS @ c + SIN @ y
    g = rows[:, 1:].T @ (SIN[:, None] * c - COS[:, None] * y)
    channels = np.vstack([radius * h * f, radius**2 * h * h * g])
    power = abs(np.fft.rfft(channels, axis=1) * ds) ** 2
    x = 2 * pi * np.fft.rfftfreq(steps, d=ds)[1:]
    spectrum = 2 * pi * (power[0, 1:] + 3 * power[1:, 1:].sum(axis=0) / (1 + x**2))
    spectrum[-1] /= 2

    def read(m):
        a = pi * x
        ratio = m * np.exp(-(m - 1) * a) * np.expm1(-2 * a) / np.expm1(-2 * m * a)
        return float((1 - ratio**2) @ spectrum * x[0])

    return np.array([read(m) for m in (2, 4, 8)])


def local_stress(xi):
    # This comparator uses the launch derivatives only, never the counts.
    g = SIN @ COVECTORS
    h = -(COVECTORS.T * COS) @ COVECTORS
    d2 = g @ ETA @ g
    raw = np.outer(g, g) - ETA * d2 / 2
    return raw + 2 * xi * (ETA * d2 - np.outer(g, g) - COS.sum() * h)


def interpret(y, radius):
    return (32 / 21) * (3 * y[..., 0] - 2 * y[..., 1]) / (COEFFICIENT * radius**4)


def packet(radius, width=384, steps=8192):
    y = np.array([slopes(local_rows(u), radius, width, steps) for u in OBS])
    source = interpret(y, radius)
    predicted = np.linalg.solve(DESIGN, source[:-1])
    return dict(
        radius=float(radius),
        slopes=y.tolist(),
        components=predicted.tolist(),
        reverse_prediction=float(HELD @ predicted),
        reverse_reading=float(source[-1]),
        held_width=float(max(abs(y[:, 2] - 13 * y[:, 1] / 8 + 11 * y[:, 0] / 16))),
    )


def report():
    expected = local_stress(1 / 6)
    panels = [packet(r) for r in RADII]
    extrapolated = (
        4 * np.array(panels[-1]["components"]) - panels[-2]["components"]
    ) / 3
    return dict(
        frames=OBS.tolist(),
        entries=frames.ENTRIES,
        registered=panels,
        extrapolated=extrapolated.tolist(),
        forecast=float(HELD @ extrapolated),
        derivative_only=[float(expected[x]) for x in frames.ENTRIES],
        reverse_target=float(OBS[-1] @ expected @ OBS[-1]),
        canonical_rest=float(local_stress(0)[0, 0]),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
