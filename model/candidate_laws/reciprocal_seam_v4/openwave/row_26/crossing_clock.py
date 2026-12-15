"""Equal-speed phase slopes from continuing v4 records on one 24-holder guide."""

import json
from pathlib import Path

import numpy as np

from ..row_23 import mixed_probe as tap

OUT = Path(__file__).with_suffix(".json")
PAIRS = (1, 2, 3, 3 / 2)


def profiles(x):
    """Wave and the two derivative launches before separate normalization."""
    u = tap.spin(x)
    d = 2 * x * x + 2 * x + 1
    up = (4 * x + 2j - (4 * x + 2) * u) / d
    upp = (4 - 4 * u - 2 * (4 * x + 2) * up) / d
    i = np.arange(tap.N)
    a, b = i // 2 - tap.TAP // 2, i % 2
    ell, ell2 = up / u, upp / u - (up / u) ** 2
    first = b * ell + 2j * a * ell.imag
    second = b * ell2 + 2j * a * ell2.imag
    return tap.wave(x) * np.array([np.ones_like(i), first, first**2 + second])


def receipt(sector, launches, mask, phase=1):
    """Taps on separate copies, all outcomes. Keep the launch scales."""
    return {
        "norms": np.linalg.norm(launches, axis=1).tolist(),
        "xy": tap.pack(
            np.array([tap.send(sector, g, phase)[[0, 2, 3]][:, mask] for g in launches])
        ),
    }


def unpack(tape):
    xy = np.asarray(tape["xy"])
    return (xy[..., 0] + 1j * xy[..., 1]) * np.array(tape["norms"])[:, None, None]


def prepare(one, two, x, phase=1, symmetry=1):
    i = np.array([w.index(2) for w in one.words])
    b, c = np.array([[w.index(j) for w in two.words] for j in (2, 3)])
    lo, hi = np.minimum(b, c), np.maximum(b, c)
    pair = (b == tap.TAP) & (c == tap.TAP + 1)
    f, g = profiles(x), tap.wave(0)
    sign = np.where(b < c, 1, symmetry)
    return {
        "input": x,
        "pilot": receipt(
            one, f[:, i], [np.flatnonzero(i == j)[0] for j in (tap.TAP, tap.TAP + 2)]
        ),
        "stop": receipt(one, g[None, i], i == tap.TAP),
        "first": receipt(two, f[:2, lo] * g[hi] * sign, pair, phase),
        "last": receipt(two, f[:2, hi] * g[lo] * sign, pair, phase),
    }


def log_derivatives(v):
    first = v[1] / v[0]
    return np.imag([first, v[2] / v[0] - first**2])


def read(tape, slot=1):
    """Relative quadratures alone, with coherent phase and derivative gains calibrated."""
    f = unpack(tape["pilot"])
    k, k2 = (log_derivatives(f[:, 0, 1]) - log_derivatives(f[:, 0, 0])) / 2
    w, w2 = log_derivatives(f[:, 0, 0]) - log_derivatives(f[:, 1, 0])
    v = w / k
    curvature = (w2 - v * k2) / (k * v) ** 2
    energy = -np.angle(f[0, 1, 0] / f[0, 0, 0])
    g = unpack(tape["stop"])[0, :, 0]
    eigen = f[0, slot, 0] / f[0, 0, 0] * g[slot] / g[0]
    slope = f[1, slot, 0] / f[0, slot, 0] - f[1, 0, 0] / f[0, 0, 0]

    def residual(key):
        h = unpack(tape[key])[:, :, 0]
        r = h[:, slot] - eigen * h[:, 0]
        return r[0], r[1] - eigen * slope * h[0, 0]

    a, da = residual("first")
    b, db = residual("last")
    return dict(
        speed=v,
        energy=energy,
        weight=curvature,
        shift=-(da / a - db / b).imag / k,
        phase=tap.pack(-a / b),
        leverage=min(abs(a), abs(b)),
    )


def signals(table):
    """Difference quotient and the two raw centre shifts per speed."""
    return [
        (a["shift"] - b["shift"]) / a["weight"]
        for a, b in zip(table[::2], table[1::2], strict=True)
    ]


def contact(x, n):
    q = 4 * (2 * x * x + 1) / (4 * x**4 + 1)
    return 2 * sum(j / (x * x + j * j / 4) for j in (n - 1, n + 1)) / q


def matrix(table):
    """Common clock, ruler, offset and synchronization plus two stopped target kernels."""
    return np.array(
        [
            [
                1,
                r["speed"],
                r["weight"],
                r["weight"] * r["energy"],
                contact(x, 1),
                contact(x, 2),
            ]
            for r, x in zip(
                table, (y for a in PAIRS for y in (a, 1 / (2 * a))), strict=True
            )
        ]
    )


def recover(table):
    design = matrix(table)
    y = np.array([r["shift"] for r in table])
    inv = np.linalg.inv(design[:6])
    coef = inv @ y[:6]
    return dict(
        coefficients=coef.tolist(),
        max_gain=np.abs(inv).sum(axis=1).tolist(),
        withheld_residual=(y[6:] - design[6:] @ coef).tolist(),
    )


def report():
    one, two = tap.words(False), tap.words(True)
    rows = {}
    for key, sym, phase in (
        ("same", 1, 1),
        ("opposite", -1, 1),
        ("changed_contact", 1, -1),
    ):
        tapes = [
            prepare(one, two, x, phase, sym) for a in PAIRS for x in (a, 1 / (2 * a))
        ]
        table = [read(t) for t in tapes]
        extra = [read(t, 2) for t in tapes]
        ratios = signals(table)
        rows[key] = dict(
            signs=tapes,
            readings=table,
            ratio=ratios,
            contrast=ratios[0] - ratios[1],
            inversion=recover(table),
            repeat_max_error=max(
                abs(a["shift"] - b["shift"]) for a, b in zip(table, extra, strict=True)
            ),
        )
    return dict(
        scope="Supplied colour waves, no physical shell calibration.",
        taps=[10, 11, 12],
        writes=[0, 2, 6],
        columns=["constant", "speed", "W", "energy W", "one", "two"],
        cases=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
