"""How much energy is forced by incoming scalar interval entropies?"""

import json
from math import atanh, exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expn

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
LEFT, RIGHT = 0.47, 0.53
ERROR = 1e-13
# Allow for floating-point quadrature before differencing. The conversion
# to a squared profile amplifies even blank-region roundoff as steps².
REPLAY_ERROR = 2e-17
NODES, WEIGHTS = leggauss(144)


def primitive(u):
    """Compact H(T), u=T/b. H'=h with the clock convention of compact_current."""
    z = np.maximum(1 - np.square(u), 1e-14)
    return -np.e * z * expn(2, 1 / z) / 2


def scale(x):
    return pi**2 * (1 - x**2) / (2 * x**2)


def slope(a, b, x, width):
    """S(a,b) for the channel with only one incident limb in view."""
    a, b = np.broadcast_arrays(a, b)
    if not (
        0.25 <= x <= 0.5
        and 0 < width <= max(pulse.WIDTHS)
        and np.all((a * (1 - x) / (1 + x) > 0.01) & (a < b) & (b < 0.99))
        and np.all(b * (1 - x) / (1 + x) < pulse.M0 - width)
    ):
        raise ValueError("require ordered endpoints on the incoming arm")
    start = np.maximum(a, pulse.M0 - width)
    half = np.maximum(np.minimum(b, pulse.M0 + width) - start, 0) / 2
    v = start[..., None] + half[..., None] * (1 + NODES)
    window = (v - a[..., None]) * (b[..., None] - v)
    h2 = primitive((v - pulse.M0) / width) ** 2
    return scale(x) * half * ((window * h2 / v**2) @ WEIGHTS) / (b - a)


def scan(x, width, steps):
    """Keep one common late endpoint in each triple of settings."""
    v = np.geomspace(LEFT, RIGHT, steps + 1)
    ratio = exp(atanh(x))
    eps = 0.04 / steps
    shifts = np.array([1 - eps, 1, 1 + eps])
    weights = (ratio - shifts) * np.array([1, -2, 1])
    readings = slope(v[:, None] * shifts, ratio * v[:, None], x, width)
    norm = -ratio * np.log1p(-(eps**2)) - (
        (1 + eps) * np.log1p(eps) + (1 - eps) * np.log1p(-eps)
    )
    answer = (readings @ weights) / (scale(x) * norm)
    cost = 4 * (ratio - 1) / (scale(x) * norm)
    return answer, cost


def lower(values, error):
    """Log-time energy bound allowing an absolute error in each averaged square."""
    if np.min(values) < -error:
        raise ValueError("negative square beyond allowance")
    lo = np.sqrt(np.maximum(values - error, 0))
    hi = np.sqrt(values + error)
    jumps = np.maximum(lo[1:] - hi[:-1], lo[:-1] - hi[1:])
    return float(
        pi
        * (len(values) - 1)
        * np.sum(np.maximum(jumps, 0) ** 2)
        / np.log(RIGHT / LEFT)
    )


def certified_lower(j, u, norm, energy, error_constant):
    """One clock slope and one squared linear overlap on the same incident law."""
    if not (norm > 0 and energy > 0 and 0 <= u <= norm * j):
        raise ValueError("inconsistent overlap and norm")
    root = sqrt(u) * energy / norm - error_constant * sqrt(max(0, j - u / norm))
    return max(0.0, root) ** 2 / energy


def control(x, width):
    """Rotate an unresolved two-component displacement. Test one extra cosine bit."""
    u = NODES
    h = primitive(u)
    v = pulse.M0 + width * u
    angle = pi * u**2
    a, b = LEFT, pulse.M0 * exp(atanh(x))
    k = (v - a) * (b - v) / ((b - a) * v**2)
    filt = v * k * h
    df = width * (a * b / v**2 - 1) * h / (b - a) + v * k * u * pulse.bump(u)
    diff = u[:, None] - u
    quotient = (filt[:, None] - filt) / np.where(diff == 0, 1, diff)
    np.fill_diagonal(quotient, df)
    variance = (WEIGHTS @ (quotient**2 @ WEIGHTS + 4 * filt**2 / (1 - u**2))) / (
        8 * pi**2
    )
    norm = width * (WEIGHTS @ (h**2 * k))
    delta = width * (WEIGHTS @ (h**2 * k * np.exp(1j * angle)))
    extra = pi * WEIGHTS @ (v * h**2 * (2 * pi * u) ** 2) / width
    multiplier = -exp(-0.5) * (1 - x**2) / (16 * x**2 * variance)
    derivative = (
        pulse.bump(u) * (width * u + v * (1 - 2 * u**2 / (1 - u**2) ** 2)) / width**2
    )
    error_constant = pi * sqrt(width * (WEIGHTS @ (derivative**2 / k)))
    return dict(
        extra_energy=float(extra),
        blank_variance=float(variance),
        nominal_yes_slope=float(multiplier * norm**2),
        rotated_yes_slope=float(multiplier * abs(delta) ** 2),
        error_constant=error_constant,
        clock_norm=float(norm),
    )


def report():
    x = 0.25
    rows = []
    for width in pulse.WIDTHS:
        energy = pulse.M0 * pulse.energy(width)[0]
        late = pulse.M0 * np.exp(atanh(x) + np.array([-0.1, 0.0, 0.1]))
        estimates = []
        for steps in (8, 32, 128):
            squares, gain = scan(x, width, steps)
            estimates.append(
                dict(
                    intervals=3 * (steps + 1),
                    estimated=lower(squares, gain * REPLAY_ERROR),
                    with_errors=lower(squares, gain * ERROR),
                )
            )
        rows.append(
            dict(
                width=width,
                energy=energy,
                late_slopes=slope(LEFT, late, x, width).tolist(),
                estimates=estimates,
                control=control(x, width),
            )
        )
    return dict(
        scope="Effective scalar clock, incoming limb only. Calculated slopes, no physical metric response.",
        radius=x,
        slope_error=ERROR,
        pulses=rows,
        measured_area_change=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
