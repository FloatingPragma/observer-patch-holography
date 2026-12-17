"""Compare three radial responses on the same angular journal."""

from math import asin, pi, sqrt

import numpy as np

from . import panel, screen

SCALE = np.array([1.0, 1 / (3 * pi), 28 / (3 * pi)])


def coeff(r):
    """Smooth extension of 6(-log(1-r²)-r²-r⁴/2-r⁶/3)/r⁴."""
    z = r**2
    rem = -np.log1p(-z) - z - z**2 / 2 - z**3 / 3
    return np.where(
        abs(z) < 0.25,
        6 * z**2 * sum(z**j / (4 + j) for j in range(30)),
        6 * rem / np.where(z == 0, 1, z**2),
    )


def parts(y, b):
    r = np.linalg.norm(y[..., :3], axis=-1)
    s = y[..., 3]
    n = y[..., :3] / np.where(r > 0, r, 1)[..., None]
    radial = np.concatenate([s[..., None] * n, -r[..., None]], axis=-1)
    centre = (b @ b) / 42
    quad = 2 * centre - (n @ b) ** 2 / 7
    h = s * (centre - (y[..., :3] @ b) ** 2 / 7)
    extra = s * (4 * r**2 * centre + coeff(r) * quad)
    return h, extra, radial


def sphere():
    z, w = np.polynomial.legendre.leggauss(12)
    a = 2 * pi * np.arange(24) / 24
    u = np.sqrt(1 - z[:, None] ** 2)
    n = np.stack([u * np.cos(a), u * np.sin(a), z[:, None] + a * 0], axis=-1)
    return n.reshape(-1, 3), np.repeat(w / 48, 24)


def fixed_volume(c, radius, b):
    """Direct first variations by the metric traces on the rim and in the ball."""
    directions, area = sphere()
    x = c[:3]
    basis = np.column_stack([np.eye(3) - np.outer(x, x) / (1 + c[3]), -x])
    axis = directions @ basis
    z, w = np.polynomial.legendre.leggauss(18)
    a = asin(radius)
    theta = np.r_[a * (1 + z) / 2, a][:, None, None]
    y = np.cos(theta) * c + np.sin(theta) * axis
    normal = -radius * c + sqrt(1 - radius**2) * axis
    h, extra, radial = parts(y, b)
    # Two columns for h times the metric and for d times dχ ⊗ dχ.
    trace = np.stack([3 * h, extra], axis=-1)
    bulk = (
        (w * np.sin(theta[:-1, 0, 0]) ** 2)
        @ np.einsum("j,ijk->ik", area, trace[:-1])
        * a
        / 2
    )
    dot = np.sum(normal * radial[-1], axis=1)
    rim = area @ np.column_stack([2 * h[-1], extra[-1] * (1 - dot**2)])
    return sqrt(1 - radius**2) / radius * bulk - radius**2 / 2 * rim


def ranges(b, radius):
    """Six independent first variations between fixed matched endpoints."""
    z, w = np.polynomial.legendre.leggauss(24)
    a = asin(radius)
    t = (a / 2 * (z + 1))[:, None, None]
    axes = np.vstack([np.eye(3), -np.eye(3)])
    y = np.concatenate([np.sin(t) * axes, np.cos(t) * np.ones((6, 1))], axis=-1)
    h, extra, _ = parts(y, b)
    return (a / 2) * ((w @ h)[:, None] + np.outer(w @ extra, SCALE - 1))


def prediction(radius):
    return 1 - 2 * radius**2 + 4 / 3 * SCALE * radius**2


def run():
    f = panel.settings()[-1]
    b = panel.observe(f, False)[1] / float(f.gain)
    forecast = screen.forecast(f, False, False)[:5]
    values = np.array(
        [
            fixed_volume(c, r, b)
            for c, r in zip(screen.CENTRES, screen.RADIUS, strict=True)
        ]
    )
    error = np.max(abs(values - forecast[:, None]))
    assert error < 1e-15
    radius = 3 / 4
    y = ranges(b, radius).mean(axis=0) / (radius * (b @ b) / 42)
    np.testing.assert_allclose(y, prediction(radius), atol=5e-14, rtol=0)
    return {
        "manifest": panel.sky.registration()["manifest"],
        "max_error": float(error),
        "range": y.tolist(),
    }


if __name__ == "__main__":
    print(run())
