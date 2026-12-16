"""An action comparison from a second pair of harmonic waves.

The two guide scores are calculated from the terminal records. The curvature
readings used to test identifiability are supplied positive and null controls.
"""

from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import toeplitz
import sympy as s

from . import shear_source as base
from . import cone_shear as cone

OUT = Path(__file__).with_suffix(".json")
N, H = 80, 18
A, B = base.A, base.B
STEP = 1 / 16
AXES = np.eye(3)
SIGNS = (-1, 1)


def pulses():
    w = np.arange(-H, H + 1) / N
    return np.array([w**4 / 4, w**3 / 3])


def menu(data):
    gram = toeplitz(base.s.ordered(data))
    drive = pulses()
    squared = (drive @ gram @ drive.T).diagonal().real
    if gram[0, 0].real < 0.5 or min(squared) <= 0:
        raise ValueError("phase calibration lost")
    norms = np.sqrt(squared)
    means = (drive @ gram.T).imag / norms[:, None]
    w = 5 / N
    template = np.array([w**3 + w / N**2, w**2 + 1 / (3 * N**2)])
    return means, means[:, H + 5] / template


def profiles(table, p):
    x, y, z = p

    def read(j, w):
        k = round(N * w)
        if abs(k) >= H or abs(N * w - k) > 1e-10:
            raise ValueError("missing interior appointment")
        return table[j, H + k]

    curl_x = curl_y = 0.0
    for u, v in product(SIGNS, repeat=2):
        curl_x += (
            u
            * (A * read(0, -u * x) - read(0, -u * A * x - v * B * z))
            / (12 * A * B**2)
        )
        curl_y += u * v * read(1, -u * A * y - v * B * z) / (8 * A * B)
    return np.array([curl_x, curl_y])


def pair(table, p, q):
    # Randomly assign arguments to banks. Sign is shared, reverse Y on arm minus.
    x1, y1 = profiles(table, p)
    x2, y2 = profiles(table, q)
    return (x1 * y2 + x2 * y1) / 2


def curl(menu, p, h):
    table, gain = menu
    total = 0.0
    for i, j, sign in ((0, 1, 1), (1, 0, -1)):
        for side, du, dv in product(SIGNS, repeat=3):
            centre = p + side * STEP * AXES[i]
            left = centre + du * h * AXES[j]
            right = centre + dv * h * AXES[2]
            total += sign * side * du * dv * pair(table, left, right)
    return float(2 * total / (gain.prod() * 8 * STEP * h**2))


def source(data):
    test = menu(data)
    readings = []
    points = [np.zeros(3)] + [sgn * STEP * e for e in AXES for sgn in SIGNS]
    for p in points:
        one, two = (curl(test, p, step) for step in (STEP, 2 * STEP))
        readings.append(
            dict(point=p.tolist(), one=one, two=two, value=(4 * one - two) / 3)
        )
    lap = sum(r["value"] - readings[0]["value"] for r in readings[1:]) / STEP**2
    return dict(gain=test[1].tolist(), panel=readings, laplacian=lap)


def recover(moments, C, degree):
    """Exact linear elimination. Keep every unconstrained coefficient explicit."""
    if degree < 1 or len(moments) != 2 * degree + 2:
        raise ValueError("need moments 0 through 2d+1")
    p = s.symbols(f"b1:{degree + 1}")
    coupling = s.Symbol("coupling")
    rhs = [C, 4] + [0] * degree
    eqs = [
        moments[i] + sum(c * moments[i + j] for j, c in enumerate(p, 1)) - coupling * r
        for i, r in enumerate(rhs)
    ]
    return s.linsolve(eqs, (coupling, *p))


def controls():
    # Choose H_yz=V(x,z), so L=−V_xxx/2 in the stationary flat example.
    x, z = cone.X, cone.Z
    h = s.zeros(4)
    b = s.Rational(1, 16)
    k = s.Rational(3, 2)
    h[2, 3] = h[3, 2] = -k * (x**5 / 30 + (z**2 - 4 * b) * x**3 / 3)
    reading = cone.recover(cone.readouts(h))
    # Unit integral even window, C is its positive x²+z² moment.
    C = s.Rational(1, 1024)
    lap = s.diff(reading, x, 2) + s.diff(reading, z, 2)
    a = reading.subs({x: 0, z: 0}) + lap * C / 4
    moments = [a, lap, 0, 0, 0, 0]
    # Add an arbitrary homogeneous oscillation with box eigenvalue -16.
    extra = [val + s.Rational(1, 7) * (-16) ** i for i, val in enumerate(moments[:4])]
    return dict(
        window=str(C),
        curve=str(reading),
        flat=[str(t) for t in moments],
        fit=str(recover(moments, C, 2)),
        with_wave=str(recover(extra, C, 1)),
        no_front=str(recover([0] * 4, C, 1)),
    )


def report():
    data = base.s.apparatus(2 * H)
    return dict(terminal=source(data), supplied_metric=controls())


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
