"""A coherent mode and one binary reading on a compact radial pulse."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")


def waveform(a, b, order):
    q = sqrt(1 - a * a)
    radius = pulse.M0 * a / q
    center = pulse.M0 / q - pulse.M0
    if b + abs(center) >= radius:
        raise ValueError("pulse must be inside diamond")
    y, w = roots_legendre(order)
    t = b * y
    z = (t - center) / radius
    s = 2 * np.arctanh(z)
    f = radius * (1 - z * z) / 2
    h = pulse.odd(t, b)
    return radius, center, t, s, f, h, b * w


def moments(a, b, order=144):
    radius, d, t, s, f, h, wt = waveform(a, b, order)
    ds = wt / f
    g = f * h
    slope = 2 * pi * pi * (ds @ (g * g))
    # Positive, all-frequency expression. At equal nodes use d(fh)/ds.
    dist = s[:, None] - s
    np.fill_diagonal(dist, 1)
    difference = (g[:, None] - g) / dist
    derivative = np.array([pulse.jet(x, b)[2] for x in t])
    np.fill_diagonal(difference, f * (f * derivative - (t - d) * h / radius))
    edges = 2 * np.arctanh((np.array([-b, b]) - d) / radius)
    outside = 1 / (s - edges[0]) + 1 / (edges[1] - s)
    d1 = ds @ (difference**2) @ ds / 2 + ds @ (outside * g * g)
    # Thermal numerator has an exponentially small tail. Remove the common
    # phase and use zero integral of h for stable small frequencies.
    x, w = roots_legendre(96)
    x, w = 8 * (1 + x), 8 * w
    s0 = 2 * np.arctanh(-d / radius)
    fourier = np.expm1(1j * np.outer(x, s - s0)) @ (wt * h)
    dn = w @ (x * abs(fourier) ** 2 / np.expm1(2 * pi * x))
    return float(slope), float(4 * pi * pi * d1), float(4 * pi * pi * dn)


def panel(a, b, order=144):
    y, norm, thermal = moments(a, b, order)
    n = thermal / norm
    blank = n / (1 + n)
    signal = y * y / norm / (1 + n) ** 2
    # Reverse the detector phase by pi above a fixed dimensionless frequency.
    radius, d, _, s, _, h, wt = waveform(a, b, order)
    edge = 3 * (radius**2 - d**2) / (2 * radius * b)
    wh = wt * h
    low = edge * wh @ np.sinc(edge * np.subtract.outer(s, s) / pi) @ wh
    fraction = 2 * pi * low / y
    return dict(
        cap=a,
        width=b,
        A=y,
        D=norm,
        DN=thermal,
        vacuum_mean=n,
        blank_click=blank,
        click_slope=signal,
        required_gap=norm / y * (1 + n) ** 2,
        entropy_of_bit_slope=-np.log(n) * signal,
        phase_edge=edge,
        phase_flip_fraction=(2 * fraction - 1) ** 2,
    )


def report():
    return dict(
        scope="Conditional mode forecasts in the prepared scalar field. Gap is no-click minus click in area entropy units.",
        compact_sha256=sha256(pulse.OUT.read_bytes()).hexdigest(),
        wide=[panel(a, pulse.WIDTHS[0]) for a in pulse.CAPS],
        narrow=[panel(a, pulse.WIDTHS[1]) for a in pulse.CAPS],
        measured_area_gap=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
