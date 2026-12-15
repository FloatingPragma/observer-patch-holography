"""Two local clock filters for the incoming pulse before the empty exterior test."""

import json
from math import atanh, exp, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import shell_readout as s

OUT = Path(__file__).with_suffix(".json")
THIRD = 1 / 240
WEIGHTS = ((1.0, 0.0), (0.0, 1.0), (1.0, -1.0))


def profiles(t, b):
    """v h, its log-time derivative and the flat-time derivative of the latter."""
    v = t + s.p.M0
    q = np.maximum(1 - (t / b) ** 2, 1e-9)
    base = s.p.bump(t / b) / b**2
    d = -2 * t / (b**2 * q**2)
    dd = -2 / (b**2 * q**2) - 8 * t**2 / (b**4 * q**3)
    h = t * base
    hp = (1 + t * d) * base
    hpp = (2 * d + t * (d * d + dd)) * base
    return np.array([v * h, v * h + v * v * hp, h + 3 * v * hp + v * v * hpp])


def bank(order=128):
    t, w = s.nodes(order)
    a = np.array([profiles(t, b) for b in s.p.WIDTHS])
    dz = w / (t + s.p.M0)
    gram = (a[:, 0] * dz) @ a[:, 0].T
    transform = np.linalg.inv(np.linalg.cholesky(gram))
    f, d, dd = (transform @ a[:, i] for i in range(3))
    noise = np.array([s.variance(t, w, g, dg) for g, dg in zip(d, dd, strict=True)])
    if np.max(abs((f * dz) @ f.T - np.eye(2))) > 1e-10:
        raise ValueError("filters do not span the pulse space")
    return t, dz, d, noise, transform


def trace(time, at, b):
    """Unit displacement Φ along a fixed areal ray at static log time."""
    m = s.p.M0 * exp(time) / sqrt(1 - at**2)
    u = m * (1 + at) - s.p.M0
    v = m * (1 - at) - s.p.M0
    return (s.p.jet(u, b)[0] - s.p.jet(v, b)[0]) / (2 * at)


def station(at, calibration):
    t, dz, d, noise, _ = calibration
    q = sqrt(1 - at * at)
    tau = np.log1p(t / s.p.M0) - atanh(at)
    gain = q / np.sqrt(noise)
    blank = (1 + np.exp(-noise * (gain / q) ** 2 / 2)) / 2
    shift = np.array([[trace(v, at, b) for v in tau] for b in (*s.p.WIDTHS, THIRD)])
    answers = []
    for coeff in (*WEIGHTS, None):
        g = shift[-1] if coeff is None else np.array(coeff) @ shift[:2]
        modes = -(d * dz) @ g
        slope = -(2 * blank - 1) * (gain * modes) ** 2 / 4
        projected = -4 * slope / ((2 * blank - 1) * gain**2)
        answers.append(
            dict(
                pulse="third" if coeff is None else list(coeff),
                slopes=slope.tolist(),
                local_power=projected.tolist(),
                sum=float(projected.sum()),
                inferred_energy=float(4 * pi * at**2 * projected.sum()),
            )
        )
    a = atanh(at)
    window = [log(1 + u / s.p.M0) - a for u in (-s.WIDE, s.WIDE)]
    return dict(
        radius=at,
        proper_gate=[q * y for y in window],
        last_static=window[1],
        gain=gain.tolist(),
        blank=blank.tolist(),
        readings=answers,
        empty_window_peak=max(
            abs(trace(v, at, b)) for b in s.p.WIDTHS for v in (-0.15, 0, 0.13)
        ),
    )


def reference():
    # Independent spatial velocity integration including a coherent difference.
    def energy(c):
        def integrand(t):
            return (
                sum(a * s.p.odd(t, b) for a, b in zip(c, s.p.WIDTHS, strict=True)) ** 2
            )

        return (
            2
            * pi
            * s.p.M0
            * s.p.quad(integrand, 0, s.WIDE, points=[s.NARROW], epsabs=1e-11)[0]
        )

    return [energy(c) for c in WEIGHTS] + [s.p.M0 * s.p.energy(THIRD)[0]]


def report(order=128):
    data = bank(order)
    return dict(
        scope="Supplied scalar field, increasing m, calibrated static clocks. Two-filter prediction, no probe or gravitational calibration.",
        pulse_sha256=s.sha256(s.p.OUT.read_bytes()).hexdigest(),
        source_energies=reference(),
        mixing=data[-1].tolist(),
        blank_variances_q1=data[-2].tolist(),
        stations=[station(x, data) for x in (1 / 5, *s.RIMS, 2 / 5)],
        measured_range_response=None,
        eta=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
