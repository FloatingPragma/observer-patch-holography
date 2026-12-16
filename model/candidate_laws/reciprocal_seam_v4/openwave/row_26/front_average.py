"""Compare a spherical aperture to a clock interval, including subleading response."""

import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from . import mark_tail as tail
from . import sky_tensor
from ..row_27 import four_signals as flight

OUT = Path(__file__).with_suffix(".json")
N = 160
WIDTH = 1 / 80
R = 3 / N
LAG = 16
EARLY = 0.5 - LAG / (2 * N)
LATE = 0.5 + LAG / (2 * N)
START = 1 / 8
DISTANCE = LAG / N - R
U, V = 1 / 4, 1 / 2


def probe(offset, shared):
    """One perpendicular direction. Source stays fixed when moving the receiver."""
    if offset not in (-2, 0, 2):
        raise ValueError("require an even offset on the three-bin pilot")
    n, g = tail.marks.shape(WIDTH, N)
    select = g != 0
    shape = n[select] - n[len(n) // 2] - offset // 2
    half = int((LAG + offset) // 2)
    path = [tail.arm(i, half, shape, shared=shared) for i in (0, 1)]
    loaded = pi * (g[select] @ (path[0] * path[1]) @ g[select])
    _, p = tail.marks.trials(WIDTH, N)
    norm = 1 / p["blank_chance"] - 1
    blank = tail.marks.blank()[LAG + offset]
    return float(4 * N * N * EARLY * (loaded - norm * blank).imag)


def contrast(shared):
    offsets = np.array([-2, 0, 2])
    z = np.array([probe(i, shared) for i in offsets])
    angles = np.linspace(0, pi, 4)
    boundaries = np.arccos(np.linspace(1, -1, 4))
    sky = np.cos(angles[:-1]) - np.cos(angles[1:])
    sphere = (np.cos(boundaries[:-1]) - np.cos(boundaries[1:])) / 2
    times = np.diff(np.arange(-3, 4, 2) / N) / (2 * R)
    return dict(
        colour=2 if shared else 3,
        receiver_offsets=offsets.tolist(),
        slopes=z.tolist(),
        sphere=float(sphere @ z),
        clock=float(times @ z),
        equal_polar_angles=float((sky / 2) @ z),
    )


def inferred(shift, mean):
    """Recover both responses in the common two-gain model."""

    def q(r):
        return sqrt(1 - r * r)

    k = 1 - q(U) * q(V)
    diff = (mean - shift) / (0.5 - k)
    return shift - diff / 2, shift + diff / 2


def imposed():
    travel = R + (EARLY - START) * log((START + DISTANCE + R) / (START + DISTANCE))
    factor = flight.light()["proper_arrival_slope"]
    cases = []
    for width, offset in ((WIDTH, 0), (1 / 160, 0), (WIDTH, -1 / 32), (WIDTH, 1 / 32)):
        E = float(sky_tensor.moments(width, offset)[1])
        cases.append(
            dict(width=width, shift=offset, energy=E, arrival_times_eta=factor * E / 4)
        )
    return dict(
        radial_difference_per_mass=2 * travel,
        clock_contrast_per_mass=factor,
        mean_radius_square=1 - sqrt((1 - U**2) * (1 - V**2)),
        implied_gains_at_zero_flight_unit_volume=inferred(0, 1),
        forecasts=cases,
    )


def report():
    return dict(
        scope="Registered guide follow-up at N=160 with supplied stops. Metric and N=960 source comparisons are separate conditional predictions.",
        aperture=dict(
            early=EARLY, late=LATE, radius=R, source_coordinate=START, distance=DISTANCE
        ),
        probes=[contrast(s) for s in (False, True)],
        geometry=imposed(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), allow_nan=False, indent=2) + "\n")
