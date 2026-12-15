"""A fixed central threshold and one independently surveyed shell for two pulses."""

from hashlib import sha256
import json
from math import erfc, exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import compact_current as p

OUT = Path(__file__).with_suffix(".json")
PHI = exp(-0.5) / sqrt(2 * pi)
WIDE, NARROW = p.WIDTHS
RIMS = p.CAPS


def nodes(order):
    # Split at both ends of the inner pulse to remove any nonsmooth joins.
    x, w = leggauss(order)
    ends = np.array([-WIDE, -NARROW, NARROW, WIDE])
    widths = np.diff(ends[:, None], axis=0) / 2
    return (ends[:-1, None] + widths * (1 + x)).ravel(), (w * widths).ravel()


def normalized(x, b):
    # Common shape, normalized up to one constant independent of width.
    return sqrt(b) * p.odd(x, b)


def derivative(x, b):
    q = np.maximum(1 - (x / b) ** 2, 1e-12)
    return p.bump(x / b) * (1 - 2 * (x / b) ** 2 / q**2) / b**1.5


def variance(x, w, y, dy):
    """Vacuum variance on a compact, real temporal test, without a Fourier cutoff."""
    d = x[:, None] - x
    slope = (y[:, None] - y) / np.where(d == 0, 1, d)
    np.fill_diagonal(slope, dy)
    inside = w @ (slope**2 @ w)
    outside = 2 * w @ (y**2 * (1 / (WIDE - x) + 1 / (WIDE + x)))
    return float((inside + outside) / (8 * pi * pi))


def readout(order=80, coeff=(1, 1)):
    x, w = nodes(order)
    f = sum(c * normalized(x, b) for c, b in zip(coeff, p.WIDTHS, strict=True))
    df = sum(c * derivative(x, b) for c, b in zip(coeff, p.WIDTHS, strict=True))
    var = variance(x, w, f, df)
    shifts = [float((f * w) @ p.odd(x, b)) / sqrt(var) for b in p.WIDTHS]
    return dict(
        variance=var, shifts=shifts, threshold_slopes=[PHI * s * s for s in shifts]
    )


def guide_shift(steps, rate=p.guide.RATE):
    """Linear shift from imaginary guide taps on the same grid for both drives."""
    g = p.guide.ordered(p.guide.tapes(4, rate))
    offsets = np.arange(-4, 5)
    kernel = -2 * np.sign(offsets) * g[abs(offsets)].imag
    dt = WIDE / steps
    t = np.arange(-steps, steps + 1) * dt
    f = normalized(t, WIDE) + normalized(t, NARROW)
    x = t[:, None] + dt * offsets
    shifts = []
    for b in p.WIDTHS:
        primitive = np.array([p.jet(z, b)[0] for z in x.ravel()]).reshape(x.shape)
        shifts.append(float(f @ (primitive @ kernel)) / 2)
    return shifts


def shell(u, v):
    if not 0 < u < v < 1:
        raise ValueError("require distinct nested positive radii inside the horizon")
    return 1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u)


def weight(u, v, yu, yv):
    return (v * yv / sqrt(1 - v * v) - u * yu / sqrt(1 - u * u)) / (
        2 * pi * shell(u, v)
    )


def prediction(b, threshold):
    mass = p.M0 * p.energy(b)[0]
    y = p.caps(b)["slopes"]
    gaps = []
    for i, j in [(0, 1), (1, 2), (0, 2)]:
        u, v = RIMS[i], RIMS[j]
        central_energy = weight(u, v, y[i], y[j])
        volume = pi * mass * shell(u, v)
        gaps.append(
            dict(
                radii=[u, v],
                energy_from_clock=central_energy,
                required_eta_volume_slope=volume,
                required_eta_blank_gap=volume / threshold,
            )
        )
    return dict(
        width=b,
        energy_from_stress=mass,
        eta_inward=[mass / (4 * a * a) for a in RIMS],
        shells=gaps,
    )


def report():
    good = readout()
    wrong = readout(coeff=(1, 0))
    return dict(
        scope="Conditional scalar pulse and common horizon units. An independent volume survey is required.",
        source_sha256=sha256(p.OUT.read_bytes()).hexdigest(),
        blank_above=erfc(1 / sqrt(2)),
        both=good,
        wide_filter_only=wrong,
        guide_shift={str(n): guide_shift(n) for n in (64, 128, 256)},
        frozen=guide_shift(64, 0),
        predictions=[
            prediction(b, s)
            for b, s in zip(p.WIDTHS, good["threshold_slopes"], strict=True)
        ],
        wrong_filter_gap_ratio=2
        * wrong["threshold_slopes"][0]
        / wrong["threshold_slopes"][1],
        measured_volume=None,
        gravity_strength=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
