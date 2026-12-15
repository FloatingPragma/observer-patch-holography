"""A smooth spherical tide comparison from three short flight directions."""

import json
from math import atanh
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
INNER, OUTER = atanh(0.25), atanh(0.5)
CENTRE, RADIUS = (INNER + OUTER) / 2, (OUTER - INNER) / 2


def window(u, width):
    """Normalized C1 compact window, evaluated inside its support only."""
    if np.any(abs(u) > 1) or width <= 0:
        raise ValueError("unit interval and positive half width required")
    k = 15 / (16 * width)
    return (
        k * (1 - u * u) ** 2,
        4 * k * u * (u * u - 1) / width,
        4 * k * (3 * u * u - 1) / width**2,
    )


def weights(x, time, half):
    """Already converted to measured front slopes, transverse, outward, inward."""
    y, yt, ytt = window(time / half, half)
    w, wx, wxx = window((x - CENTRE) / RADIUS, RADIUS)
    r = np.tanh(x)
    h = 1 - r * r
    # p = tanh(x) sinh²(x) / 12.
    p = r**3 / (12 * h)
    px = (3 * r * r + 2 * r**4 / h) / 12
    pxx = (6 * r * h + 8 * r**3 + 4 * r**5 / h) / 12
    v, vx, vxx = w * p, wx * p + w * px, wxx * p + 2 * wx * px + w * pxx
    a = y * (vxx + vx / r - v * h / r**2)
    c = -2 * yt * (vx + v / r)
    d = ytt * v + y * (vx / r + v * h / r**2)
    return np.stack((a - d, d / 2 + c / 4, d / 2 - c / 4))


def readings(a, c, d):
    return np.array(np.broadcast_arrays(a, a + 2 * c + d, a - 2 * c + d))


def control(name, x, t):
    r = np.tanh(x)
    if name == "unit_mass":
        k = 2 / (r * (1 - r * r))
        return readings(k, 0, k)
    if name == "same_radial":
        return readings(1, 0, -1)
    if name == "same_tangent_out":
        return readings(0, -0.5, 1)
    if name == "same_tangent_in":
        return readings(0, 0.5, 1)
    if name == "chart_motion":
        # Relabel T by T+t² sin x and x by x+exp(t) cos x, to first order.
        g = np.exp(t) * np.cos(x)
        return readings(
            2 * g / r - 4 * t * np.sin(x),
            g - t * t * np.cos(x),
            -2 * np.exp(t) * np.sin(x) - 2 * g / r,
        )
    if name == "conformal":
        return readings(0, 0, 0)
    raise ValueError(name)


def survey(n=48, half=0.05):
    nodes, coeff = np.polynomial.legendre.leggauss(n)
    x, t = np.meshgrid(CENTRE + RADIUS * nodes, half * nodes)
    k = weights(x, t, half) * np.outer(coeff, coeff) * half * RADIUS
    results = {}
    for name in (
        "unit_mass",
        "conformal",
        "chart_motion",
        "same_radial",
        "same_tangent_out",
        "same_tangent_in",
    ):
        signals = control(name, x, t)
        val = k * (signals[:, None, None] if signals.ndim == 1 else signals)
        results[name] = dict(
            parts=val.sum(axis=(1, 2)).tolist(), total=float(val.sum())
        )
    return dict(
        order=n, halfwidth=half, controls=results, absolute_weight=float(abs(k).sum())
    )


if __name__ == "__main__":
    OUT.write_text(
        json.dumps(
            dict(
                scope="Synthetic metric controls in unit de Sitter coordinates. No measured physical flights.",
                surveys=[survey(), survey(96), survey(96, 0.025)],
            ),
            allow_nan=False,
            indent=2,
        )
        + "\n"
    )
