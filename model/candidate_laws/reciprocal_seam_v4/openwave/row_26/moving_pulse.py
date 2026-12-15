"""Compact scalar source seen from moving caps in the supplied unit de Sitter chart."""

from functools import lru_cache
import json
from math import exp, hypot, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expn

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
STAR = 0.5
BOXES = ((0.20, 0, 0, 0.20), (0.25, -0.20, 0.13, 0.005))


def tips(r, tau, b):
    m = STAR * exp(tau)
    q, gamma = sqrt(1 - r * r), hypot(1, b)
    return np.array(
        [m * np.array([q, sign * b * r]) / (1 - sign * gamma * r) for sign in (-1, 1)]
    )


def margins(lo, start, end, bound, collar=0.0):
    """Four endpoint clearances for the whole box by monotonicity."""
    b = bound + collar
    lo, hi = lo - collar, 0.5 + collar
    start, end = start - collar, end + collar
    a, _ = tips(hi, start, b)
    _, d = tips(hi, end, b)
    c, _ = tips(lo, end, b)
    _, e = tips(lo, start, b)
    width = max(pulse.WIDTHS)
    return [
        a.sum() - 0.01,
        0.99 - d.sum(),
        STAR - width - (c[0] - c[1]),
        e[0] - e[1] - STAR - width,
    ]


def frame(r, tau, b):
    a, z = tips(r, tau, b)
    half = (z - a) / 2
    radius = sqrt(half[0] ** 2 - half[1] ** 2)
    return (a + z) / 2, half / radius, radius


def forecast(width, r, tau, b, offset=0.0):
    m = STAR * exp(tau)
    q, gamma = sqrt(1 - r * r), hypot(1, b)
    mass, inertia = pulse.energy(width)
    even = gamma * (
        STAR * mass / q
        - ((m * m + STAR * STAR + offset * offset) * mass + inertia) / (2 * m)
    )
    odd = b * (STAR - m * q) * offset * mass / (q * m)
    return 2 * pi * q / r * (even + odd)


@lru_cache(maxsize=8)
def nodes(n):
    return leggauss(n)


def initial(width, r, tau, b, offset=0.0):
    """Integrate the time component of the flat diamond vector on the release."""
    (time, centre), (g, s), radius = frame(r, tau, b)
    rho, weight = nodes(120)
    rho = width * (rho + 1) / 2
    xi, angle = nodes(3)
    x = offset + rho[:, None] * xi
    space2 = (x - centre) ** 2 + rho[:, None] ** 2 * (1 - xi**2)
    dt = STAR - time
    ft = (g * (radius**2 + dt**2 - space2) - 2 * dt * (g * dt - s * (x - centre))) / (
        2 * radius
    )
    return pi**2 * width * ((weight * pulse.odd(rho, width) ** 2) @ ft @ angle)


def wave(t, width):
    v = np.maximum(1 - (t / width) ** 2, 1e-12)
    return -np.e * v * expn(2, 1 / v) / 2, pulse.odd(t, width)


def waist(width, r, tau, b, offset=0.0, order=104):
    """Propagate to the tilted flat waist and integrate canonical coherent cost."""
    a, z = tips(r, tau, b)
    if (
        a[0] + abs(a[1] - offset) + width >= STAR
        or z[0] - abs(z[1] - offset) - width <= STAR
    ):
        raise ValueError("initial support crosses the diamond")
    if a[0] - abs(a[1]) <= 0.01 or z[0] + abs(z[1]) >= 0.99:
        raise ValueError("outside the prepared region")
    (time, centre), (g, s), radius = frame(r, tau, b)
    xi, angle = nodes(20)
    d = time - STAR + (offset - centre) * s / g
    v = xi * s / g
    # Endpoints of the two compact primitives on each radial line.
    knots = np.array(
        [(sigma * width - d) / (v + sign) for sigma in (-1, 1) for sign in (-1, 1)]
    )
    limits = np.sort(np.vstack([np.zeros_like(xi), np.maximum(knots, 0)]), axis=0)
    zeta, weight = nodes(order)
    total = 0.0
    for lo, hi in zip(limits[:-1], limits[1:], strict=True):
        if np.all(hi <= lo):
            continue
        rho = lo + (hi - lo) * (zeta[:, None] + 1) / 2
        t = d + rho * v
        p, hp = wave(t + rho, width)
        m, hm = wave(t - rho, width)
        w = (p - m) / (2 * rho)
        wt = (hp - hm) / (2 * rho)
        wr = ((hp + hm) / 2 - w) / rho
        grad2 = (
            (g * wt + s * xi * wr) ** 2
            + (s * wt + g * xi * wr) ** 2
            + (1 - xi**2) * wr**2
        )
        space2 = ((rho * xi + offset - centre) / g) ** 2 + rho**2 * (1 - xi**2)
        f = (radius**2 - space2) / (2 * radius)
        assert np.min(f) > 0
        total += (weight @ (rho**2 * (f * grad2 + w**2 / radius))) @ (
            angle * (hi - lo) / 2
        )
    return 2 * pi**2 * total / g


def read():
    rows = []
    for width in pulse.WIDTHS:
        for tau, b in [(0, 0.2), (-0.20, 0.005), (0.13, -0.005)]:
            for r in ([0.2] if tau == 0 else []) + [0.25, 0.375, 0.5]:
                args = width, r, tau, b
                rows.append(
                    dict(
                        width=width,
                        r=r,
                        tau=tau,
                        b=b,
                        initial=initial(*args),
                        waist=waist(*args),
                        prediction=forecast(*args),
                    )
                )
    return dict(
        margins=[margins(*box, collar=0.0001) for box in BOXES],
        rows=rows,
        shifted=[waist(pulse.WIDTHS[0], 0.5, 0, b, 0.01) for b in (-0.2, 0.2)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2, allow_nan=False) + "\n")
