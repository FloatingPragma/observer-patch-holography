"""One random-delay bit and a separate compact-wave Killing energy check."""

from hashlib import sha256
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
DELTA = 1 / 1280
LENGTH = 4 * pi * DELTA / 3
SLOPE = -exp(-0.5) * LENGTH**2 / 4
CENTRE = pulse.M0


def profile(time, b, taps=None, order=36):
    """Parabolic average. Optional finite drive from the two prepared guide paths."""
    x, w = leggauss(order)
    times = time[:, None] + x * DELTA
    if taps is None:
        values = pulse.odd(times, b)
    else:
        dt = 1 / 10240
        values = np.zeros_like(times)
        for lag, coeff in zip(range(-4, 5), taps, strict=True):
            if coeff:
                pos = times + lag * dt
                values += (
                    coeff
                    * np.array([pulse.jet(t, b)[0] for t in pos.ravel()]).reshape(
                        pos.shape
                    )
                    / (2 * dt)
                )
    return values @ (w * (0.75 * (1 - x**2)))


def drive(rate):
    tape = pulse.guide.ordered(pulse.guide.tapes(4, rate))
    lags = np.arange(-4, 5)
    return -2 * np.sign(lags) * tape[abs(lags)].imag


def query(m, x, b, taps=None, count=2048):
    r = m * x
    assert abs(m - CENTRE) + r + DELTA < 0.49
    z = 2 * (np.arange(count) + 0.5) / count - 1
    delays = (m - CENTRE) - r * z
    live = delays[abs(delays) <= b + DELTA + 1 / 1024]
    words = profile(live, b, taps)
    power = words @ words / count
    return dict(
        radius=x,
        m=m,
        bit_slope=float(SLOPE * power),
        compactness=float(pi * m * power),
        coherent_control=float(pi * m * (words.sum() / count) ** 2),
    )


def interior(m, x, b):
    """Finite aperture and rim correction from the pulse endpoints."""
    r = x * m
    lo, hi = m - CENTRE - r, m - CENTRE + r
    left, right = max(lo, -b), min(hi, b)
    z, w = leggauss(128)
    y = (left + right) / 2 + (right - left) * z / 2
    bulk = pi * max(right - left, 0) / 2 * (w @ ((CENTRE + y) * pulse.odd(y, b) ** 2))
    hp, p, _ = pulse.jet(hi, b)
    hm, n, _ = pulse.jet(lo, b)
    field = (hp - hm) / 2
    rim = 2 * pi / 3 * field * (m * field / r + m * (p + n) + r * (p - n))
    return dict(radius=x, m=m, sky=float(bulk), rim=rim, energy=float(bulk - rim))


def report():
    tap = drive(pulse.guide.RATE)
    rows = []
    for b in pulse.WIDTHS:
        z, w = leggauss(180)
        y = z * (b + DELTA)
        e = pi * CENTRE * (b + DELTA) * (w @ profile(y, b) ** 2)
        examples = [
            (CENTRE * exp(t) / sqrt(1 - x * x), x)
            for t in (-0.20, 0, 0.13)
            for x in pulse.CAPS
        ]
        mesh = [query(m, x, b, tap) for m, x in examples]
        rows.append(
            dict(
                width=b,
                energy=CENTRE * pulse.energy(b)[0],
                smoothed_energy=float(e),
                sampler=[query(m, x, b) for m, x in examples],
                guide_compactness=[t["compactness"] for t in mesh],
                frozen=query(*examples[0], b, drive(0))["compactness"],
                crossing=[
                    interior(epoch / sqrt(1 - x * x), x, b)
                    for epoch in (0.496, 0.504)
                    for x in (1 / 128, 1 / 64)
                ],
            )
        )
    return dict(
        scope="Effective scalar comparison. Timing and gain supplied, no metric response.",
        reference_sha256=sha256(pulse.OUT.read_bytes()).hexdigest(),
        blank_probability=(1 + exp(-0.5)) / 2,
        half_width=DELTA,
        arms=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
