"""A pooled feedback intervention on the two sign banks."""

from itertools import product
import json
from math import asin, cos, exp, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import guide_control, shear_source as src

OUT = Path(__file__).with_suffix(".json")
EARLY, ANGLE = src.H + 3, pi / 2
COPIES = (1, 2, 8, 64, 1024)
SIGNS = (1, -1)


def setup():
    # Translate all 17 appointments by one sweep together.
    v = np.linalg.qr(guide_control.returns(src.H + 1), mode="r")
    b = v @ src.envelope().T
    b /= np.linalg.norm(b, axis=0)
    return v, b


def kick(v, theta):
    w = np.r_[0, v]
    j = np.zeros((len(w),) * 2, complex)
    j[:, 0], j[0] = w, w.conj()
    return np.eye(len(w)) + 1j * sin(theta) * j + (cos(theta) - 1) * (j @ j)


def measured(v, b, copies, lag=1, feedback=True):
    g = kick(v[:, EARLY], ANGLE / sqrt(copies))
    f = kick(v[:, EARLY + lag], ANGLE / sqrt(copies))
    angle = asin(1 / sqrt(copies)) / 2
    bank = {}
    for i, sign in product((0, 1), SIGNS):
        x = np.r_[cos(angle), -1j * sign * sin(angle) * b[:, i]]
        bank[i, sign] = x

    def later(x, xi):
        # Two coherent alternatives after each first flag. Only the
        # single-pair matrix elements are raised to the copy count.
        value = 0j
        for r in SIGNS:
            y = g.conj().T @ x if feedback and r < 0 else x
            arms = [(1, y), (-1j * xi * r, g @ y)]
            for (a, u), (d, w) in product(arms, repeat=2):
                value += np.conj(a) * d * (u.conj() @ f @ w) ** copies / 4
        return value

    rates = []
    local = []
    for arm, xi in product(SIGNS, repeat=2):
        hit = single = 0.0
        for i, sign in product((0, 1), SIGNS):
            x, y = bank[i, sign], bank[1 - i, arm * (-1) ** i * sign]
            a = later(x, xi)
            single += a.real / 4
            hit += (a * (y.conj() @ f @ y) ** copies).real / 4
        rates.append(float((1 + hit) / 2))
        local.append(float((1 + single) / 2))
    contrast = 2 * (rates[0] - rates[1] - rates[2] + rates[3])
    return dict(probabilities=rates, x_only=local, contrast=contrast)


def gaussian(lag):
    # Independent prediction from the four-setting transfer calibration.
    table, _ = src.response()
    f, g = ANGLE * table[:, EARLY + lag], ANGLE * table[:, EARLY]
    c = ANGLE**2 * src.s.ordered(src.s.apparatus(2 * src.H))[lag]
    contrast = 0.0
    for arm, pm in product(SIGNS, repeat=2):
        phases = f + arm * np.array([1, -1]) * f[::-1] + pm * g
        variance = 3 * ANGLE**2 + 2 * pm * c.real
        contrast -= arm * pm * sin(c.imag) * exp(-variance / 2) * np.cos(phases).mean()
    return float(contrast)


def report():
    v, b = setup()
    return dict(
        order=["++", "+-", "-+", "--"],
        rows=[
            dict(
                copies=m,
                **measured(v, b, m),
                lag_two=measured(v, b, m, lag=2)["contrast"],
                no_feedback=measured(v, b, m, feedback=False)["contrast"],
            )
            for m in COPIES
        ],
        gaussian=[gaussian(lag) for lag in (1, 2)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
