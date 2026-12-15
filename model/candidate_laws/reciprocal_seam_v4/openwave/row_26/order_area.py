"""C's radar-bin populations and pair order as a spherical area and release test."""

import json
from math import atanh, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
U, V, DT = 0.25, 0.5, 0.1
LEFT, RIGHT = atanh(U), atanh(V)
MID, HALF = (LEFT + RIGHT) / 2, (RIGHT - LEFT) / 2
NODES, WEIGHTS = leggauss(48)


def order(h, a, k=1.0):
    """Exact ordered fraction on the selected optical hyperbolic controls."""
    if h <= 0 or k <= 0 or np.any(h >= 2 * a):
        raise ValueError("require positive scale and unsaturated order fraction")
    return (np.sinh(k * h / 2) / np.sinh(k * a)) ** 2


def control(name, time, a, h=0.0):
    """Inputs c and p are changes in log population and log ordered fraction."""
    r = np.tanh(a)
    if name == "same_counts":
        return 0.0, (h / np.tanh(h / 2) if h else 2) - 2 * a / r
    if name == "same_section":
        return 4 * r**2 * (time / DT) ** 2, 0.0
    if name == "density_drift":
        return 4 * r**2, 0.0
    if name == "unit_mass":
        # In radar coordinates choose the free integration constant so dR(LEFT)=0.
        def integral(b):
            return np.log(np.sinh(b)) + np.sinh(b) ** 2 / 2

        dr = -2 * (1 - r**2) * (integral(a) - integral(LEFT))
        area = dr / r
        clock = -(r * dr + 1 / r) / (1 - r**2)
        return 2 * (clock + area), 2 * (clock - area)
    raise ValueError(name)


def shell(read):
    """Response of the volume at fixed areal rims, including both displacements."""
    a = MID + HALF * NODES
    r = np.tanh(a)
    c, p = read(0.0, a)
    total = pi * HALF * WEIGHTS @ (r**2 / np.cosh(a) * (3 * c - p))

    def boundary(b):
        c, p = read(0.0, b)
        return pi * np.tanh(b) ** 3 * np.cosh(b) * (c - p)

    return float(total + boundary(LEFT) - boundary(RIGHT))


def release(read):
    """A smooth weighted release estimate using no derivatives of measurements."""
    x, y = NODES[:, None], NODES[None, :]
    a, time = MID + HALF * x, DT * y
    r = np.tanh(a)
    q2 = 1 - r**2
    c, p = read(time, a)
    w = (1 - x**2) ** 2 * (1 - y**2) ** 2
    da = -4 * x * (1 - x**2) * (1 - y**2) ** 2 / HALF
    dtt = (1 - x**2) ** 2 * (12 * y**2 - 4) / DT**2
    ka = (4 * r**3 + 2 * r**5 / q2) * w + r**4 / q2 * da - r**3 / q2 * dtt
    kb = (2 * r**3 - 2 * r * q2) * w - r**2 * da
    values = ka * (c - p) / 4 + kb * (c + p) / 4
    return float((WEIGHTS @ values @ WEIGHTS) / (WEIGHTS @ w @ WEIGHTS))


def target(b):
    """Use D's velocity on the ordinary arm and an independent hidden rotation."""

    def added(t):
        profile = pulse.jet(t, b)[0]
        return pi * (pulse.M0 + t) * (profile * 2 * pi * t / b**2) ** 2

    e = pulse.energy(b)[0] / 2
    twin = e + quad(added, -b, b)[0]
    weight = pi * (1 / sqrt(1 - V**2) - 1 / sqrt(1 - U**2))
    return dict(
        width=b,
        eta_volume=[e * weight, twin * weight],
        eta_release=[e / 4, twin / 4],
    )


def report():
    controls = {}
    for name in ("same_counts", "same_section", "density_drift", "unit_mass"):
        controls[name] = dict(
            shell_estimate=shell(lambda t, a: control(name, t, a)),
            release_estimate=release(lambda t, a: control(name, t, a)),
        )
    return dict(
        scope="Synthetic controls and scalar targets. No gravity or marker calibration measured.",
        controls=controls,
        targets=[target(b) for b in pulse.WIDTHS],
        blank_order=[float(order(0.02, a)) for a in (LEFT, RIGHT)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
