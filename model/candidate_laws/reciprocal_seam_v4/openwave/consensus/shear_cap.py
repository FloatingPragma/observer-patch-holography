"""Same shear, two tilted de Sitter caps. Distances and clock gains supplied."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import shear_source as shear

OUT = Path(__file__).with_suffix(".json")
M0 = 0.5
P = np.array([shear.SIDE, 0.0, 0.0])


def direct(a, b):
    """Integrate the normal stress on the actual curved section in this model."""
    z, w = leggauss(12)
    r = (1 + z[:, None, None]) * a / 2
    u = z[None, :, None]
    q = np.sqrt(1 - r * r)
    length = np.linalg.norm(b)
    gamma = np.hypot(1, length)
    axis = b / length if length else np.array([0.0, 0.0, 1.0])
    ex = np.array([1.0, 0.0, 0.0])
    # Four azimuths integrate the quadratic angular dependence exactly.
    ey = np.cross(axis, ex)
    e = np.array([ex, ey, -ex, -ey])
    m = M0 / (q - length * r * u)
    dx = (m * r)[..., None] * (
        gamma * u[..., None] * axis + np.sqrt(1 - u**2)[..., None] * e
    )
    normal = m[..., None] * (b + gamma * dx / M0)
    x, y, _ = np.moveaxis(P + dx, -1, 0)
    nx, ny, nz = np.moveaxis(normal, -1, 0)
    stress = m**2 * nz * (x * ny - y * nx)
    # Rationalize q(r)-q(a) for the small caps.
    kernel = (a**2 - r**2) / (a * (q + sqrt(1 - a**2)))
    radial = np.mean(kernel * stress * r**2 / q, axis=2)
    return float(2 * pi**2 * a * (w @ radial @ w))


def cap(a, by, bz):
    b = np.array([0.0, by, bz])
    gamma = sqrt(1 + b @ b)
    if not 0 < gamma * a < 1:
        raise ValueError("tips leave the expanding chart")
    t = a * np.array([-1, 1])
    gain = M0 / (1 - gamma * t)
    tips = np.column_stack((gain * sqrt(1 - a**2), P + (t * gain)[:, None] * b))
    delay = abs(tips[:, 0] - M0) + np.linalg.norm(tips[:, 1:], axis=1)
    if max(delay) >= shear.H / shear.N:
        raise ValueError("outside the chosen polynomial window")
    radius = M0 * a / sqrt(1 - (gamma * a) ** 2)
    k = 8 * pi**2 / 15 * M0**4 * a**4 * shear.SIDE * by * bz
    exact = k / (1 - (gamma * a) ** 2) ** 3
    return dict(
        areal_radius=a,
        spatial_boost=b.tolist(),
        flat_centre=tips.mean(axis=0).tolist(),
        flat_radius=radius,
        delay_margin=float(shear.H / shear.N - max(delay)),
        leading=k,
        predicted=exact,
        curved_integral=direct(a, b),
        parity_limit=7 * exact / 8,
    )


def report():
    a = 1 / 80
    first, other, held = cap(a, 1, 1), cap(a, 2, 2), cap(a / 2, 2, 2)
    return dict(
        scope="Scalar first derivatives in nats, supplied unit de Sitter chart",
        comparisons=[first, other, held, cap(a, -1, 1), cap(a, 0, 0)],
        boost_ratio=other["predicted"] / first["predicted"],
        held_over_first=held["predicted"] / first["predicted"],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
