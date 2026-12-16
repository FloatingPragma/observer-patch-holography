"""The launcher's sign conditioned on one quantum register or on one recorded answer."""

import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from . import signed_marks as marks

pulse = marks.p
OUT = Path(__file__).with_suffix(".json")


def quantum_and_record(alpha, occupation):
    """Slopes of Holevo information and maximum one-copy Fisher information / 2."""
    power = np.abs(alpha) ** 2
    n = np.asarray(occupation)
    return float(power @ np.log1p(1 / n)), float(power @ (2 / (1 + 2 * n)))


def guide(width, n):
    stops, data = marks.trials(width, n)
    # One pair, xi=1. Undo the attenuation to get the derivative at zero.
    empty = data["blank_chance"]
    agreement = data["agree"]
    tap = int(np.argmax(agreement))
    return dict(
        sweeps_per_unit=n,
        peak_distance_from_centre=int(abs(stops[tap] - n * (pulse.M0 - marks.ORIGIN))),
        tap_slope=float((agreement[tap] - 0.5) / empty**2),
        all_pairs_bound=float(2 * (1 / empty - 1)),
    )


def field(width, high=256, order=240):
    """Central aperture R, positive-frequency integration of the odd pulse."""
    radius = pulse.R
    a, da = roots_legendre(order)
    time = width * (1 + a) / 2
    weighted = width * da * pulse.odd(time, width)
    clock = 2 * np.arctanh(time / radius)
    z, dz = roots_legendre(16)
    y = (np.arange(0, high, 2)[:, None] + 1 + z).ravel()
    dy = np.tile(dz, high // 2)

    # Flat frequency omega=y/width, thermal frequency x=y R/(2 width).
    scale = radius / (2 * width)
    flat = np.sin(np.outer(y, time / width)) @ weighted
    thermal = np.sin(np.outer(y, scale * clock)) @ weighted
    measured = float(2 * (dy / y) @ (thermal**2 * np.tanh(pi * scale * y)))
    return dict(
        global_bound=float(2 * (dy / y) @ flat**2),
        thermal_quadrature=measured,
        quadrature_sign=2 / pi * measured,
        number_sign=0,
        thermal_entropy=float(2 * pi * scale * dy @ thermal**2),
        stress=pulse.clock(radius, width),
    )


def report():
    return dict(
        units="Information slopes in nats per t. One fair sign per release.",
        aperture=pulse.R,
        cases=[
            dict(width=w, finite=guide(w, round(64 / w)), field=field(w))
            for w in pulse.WIDTHS
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
