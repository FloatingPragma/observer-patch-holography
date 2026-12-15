"""Minimal angular inputs to an exterior sign theorem. Geometries are controls."""

from math import asin, exp, log, sqrt
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import turn_slope as turn

OUT = Path(__file__).with_suffix(".json")
U, W, V = 0.25, 0.375, 0.5


def q(r):
    return sqrt(1 - r * r)


def gain(r):
    return r / q(r) - q(r) / r


def red(r):
    return 1 / (U * q(U) ** 2) - 1 / (r * q(r) ** 2)


def metric(r, t, version):
    # t= drive in units where the target release coefficient is one.
    # In the conformal control r is the *old* areal coordinate.
    f = sqrt(1 - r * r - 2 * t / r)
    n = f * q(U) / sqrt(q(U) ** 2 - 2 * t / U)
    s = 1
    if version == "conformal":
        s = exp(t * (r - U) * (V - r) / r)
    elif version == "clock":
        n *= exp(t * (r - U) * (V - r))
    elif version != "target":
        raise ValueError(version)
    return r * s, s / f, n * s


def read(t, version="target", launch=0.5, moving=True):
    """Receivers follow fixed chart labels, including the moving physical rim."""
    b = U * launch / q(U)

    def bearing(x):
        r, _, n = metric(x, t, version)
        return b * n / r

    def track(x):
        r, a, n = metric(x, t, version)
        proj = bearing(x)
        radial = sqrt(1 - proj * proj)
        return a * proj / (r * radial), a / (n * radial)

    def count(x):
        angle = asin(bearing(x))
        return track(x)[0] / np.tan(angle)

    # Recover Middle's radius from two independently timed local arrivals.
    intervals = metric(W, t, version)[2] / metric(U, t, version)[2]
    w = U * intervals * launch / bearing(W) if moving else W

    def compensate(a, z):
        return quad(lambda x: 1 / (x * q(x)), a, z)[0]

    first = quad(count, U, W)[0] - compensate(U, w)
    second = quad(count, W, V)[0] - compensate(w, V)
    phi = quad(lambda x: track(x)[0], U, V)[0]
    travel = quad(lambda x: track(x)[1], U, V)[0]
    return np.array(
        [
            first / (gain(W) - gain(U)),
            second / (gain(V) - gain(W)),
            log(bearing(V) / launch * V / U * q(U) / q(V)),
            log(bearing(W) / launch * w / U * q(U) / q(w)),
            phi,
            travel,
            w,
        ]
    )


def slope(version, launch=0.5, moving=True):
    def der(h):
        return (
            read(h, version, launch, moving) - read(-h, version, launch, moving)
        ) / (2 * h)

    return (4 * der(1e-5) - der(2e-5)) / 3


def report():
    energy = json.loads(turn.OUT.read_bytes())
    predictions = []
    for p in energy["pulses"]:
        t = p["entropy_pair_E"] / 4
        predictions.append(
            dict(
                width=p["width"],
                eta_times_mean=t,
                eta_times_raw_J_changes_fixed_rims=[
                    t * (gain(W) - gain(U)),
                    t * (gain(V) - gain(W)),
                ],
                eta_times_log_outer=t * red(V),
                eta_times_log_middle=t * red(W),
            )
        )
    return dict(
        scope="Static spherical controls, pulse forecasts, no observed path or physical ceiling.",
        radii=[U, W, V],
        predictions=predictions,
        order=[
            "inner mean",
            "outer mean",
            "outer log ratio",
            "middle log ratio",
            "landing",
            "travel",
            "middle radius",
        ],
        control_derivatives={
            v: slope(v).tolist() for v in ("target", "conformal", "clock")
        },
        missed_rim_correction=slope("conformal", moving=False).tolist(),
        held={
            str(k): dict(
                blank=read(0, launch=k).tolist(),
                slopes=slope("target", launch=k).tolist(),
            )
            for k in (0.5, 1 / 3)
        },
        observed_means=None,
        measured_local_bounds=None,
        measured_eta=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
