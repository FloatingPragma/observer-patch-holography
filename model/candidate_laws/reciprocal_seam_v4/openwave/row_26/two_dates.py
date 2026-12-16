"""Invert a direction-tagged position signal on two translated releases."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import four_taps as t

OUT = Path(__file__).with_suffix(".json")
U = np.array([1.0, 0.0, 0.0])
CENTER = 360
SHIFT = 6
CASES = (
    ("near", 60, U, (-30, 30)),
    ("far", 120, U, (-30, 30)),
    ("reversed", 120, -U, (-30, 30)),
    ("oblique", 120, np.array([2, -3, 6]) / 7, (-30, 30)),
    ("clock", 120, U, (-15, 47)),
    ("short", sqrt(60 * 120), np.array([0.5, sqrt(0.75), 0]), (-30, 30)),
)


def station(date, delay, e, shift):
    """Raw home and direction times home, via azimuthal averaging only."""
    sky = t.rim.sky
    _, base, gain = t.response()
    _, products = sky.signs(shift / t.N)
    edges = np.arange(len(products) + 1) - 0.5 - CENTER
    assert edges[0] <= date - delay and date + delay <= edges[-1]
    lo, hi = edges[:-1][products > 0], edges[1:][products > 0]
    if len(lo) and (min(lo) < date - delay or max(hi) > date + delay):
        raise ValueError("signal bin is cut")
    z = np.clip((edges - date) / delay, -1, 1)
    w = np.diff(z)
    first = np.diff(z * z) / 2
    second = np.diff(z**3) / 3
    axis = U @ e
    mean = axis * first @ products
    vec = (
        axis * e * (second @ products) + (U - axis * e) * ((w - second) @ products) / 2
    )
    return np.r_[base[-1, 2], np.zeros(3)] + gain[-1, 2] * np.r_[mean, vec]


def measure(delay, e, dates, shifts=(0, SHIFT)):
    b = t.response()[1][-1, 2]
    settings = np.array([[station(a, delay, e, x) for x in shifts] for a in dates])
    # Reverse the second mask before release. The uncorrelated baseline is common.
    settings[1] *= -1
    settings[1, :, 0] += 2 * b
    return settings


def recover(settings, baseline, k, blank):
    out = []
    for i, slot in enumerate(settings):
        d = (-1) ** i * (slot[:, 0] - baseline)
        contrast = d[1] - d[0]
        if abs(contrast) < 1e-13:
            raise ValueError("unresolved projection")
        a = -SHIFT * d[0] / contrast
        v = (-1) ** i * (slot[1, 1:] - slot[0, 1:]) / ((SHIFT - 2 * a) * contrast)
        w = np.sign(contrast) * (U @ v) / np.linalg.norm(v)
        h = (w + sqrt(w * w + 8)) / 2
        axis = np.sign(contrast) * sqrt((h * h - 1) / 3)
        delay = h / (2 * abs(axis) * np.linalg.norm(v))
        e = (2 * delay * v + U / axis) / 3
        power = delay**2 * contrast / (SHIFT * k * axis)
        out.append(
            dict(
                date=float(a),
                delay=float(delay),
                direction=e.tolist(),
                power=float(power),
            )
        )
    a, b = [s["date"] for s in out]
    age = (15 * b - 17 * a) / 2
    return dict(
        slots=out,
        sweeps_per_unit=16 * (b - a),
        age=age,
        energies=[float(2 * age * s["power"] / blank**2) for s in out],
    )


def report():
    c, products = t.rim.sky.signs(0)
    _, base, gain = t.response()
    b, k = map(float, (base[-1, 2], gain[-1, 2]))
    rows = []
    for name, r, e, dates in CASES:
        settings = measure(r, e, dates)
        pooled = np.array([t.EARLY, 1 - t.EARLY]) @ settings[:, :, 0]
        rows.append(
            dict(
                case=name,
                raw=settings.tolist(),
                pooled=pooled.tolist(),
                recovered=recover(settings, b, k, c),
            )
        )
    return dict(
        scope="Supplied sweep delays. Observed variables are slot, direction and fourth home bit. Simulated expectations.",
        timing_offsets=[0, SHIFT],
        mask=U.tolist(),
        baseline=b,
        price=k,
        blank=float(c),
        sign_total=float(sum(products)),
        solo_energy=t.rim.source(0)["E"],
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
