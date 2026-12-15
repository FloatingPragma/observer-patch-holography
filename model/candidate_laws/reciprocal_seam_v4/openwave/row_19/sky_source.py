"""Marked sign agreements on two radial menus of four separate guide sources."""

import json
from math import pi
from pathlib import Path

from ..row_26 import signed_marks as signs
from ..row_26.sky_clock import sky

OUT = Path(__file__).with_suffix(".json")
U, V = 1 / 8, 3 / 16
PROFILES = {"A": (0, 0, 1 / 2, 1 / 2), "B": (0, 1 / 4, 1 / 4, 1 / 4)}
N = 960
WIDTH = 1 / 80


def draws(w, radius):
    """Two end nodes integrate d times a 1/d response exactly."""
    if not radius:
        return [(w, 1)]
    return [(d, d / (2 * radius)) for d in (radius - w, radius + w)]


def run(shift):
    distances = sorted(
        {d for w in (U, V) for r in (0, 1 / 4, 1 / 2) for d, _ in draws(w, r)}
    )
    shots = {}
    for d in distances:
        row = sky(WIDTH, N, d, shift=shift)
        shots[d] = {k: row[k] for k in ("first", "last", "blank", "marked")}
    blank = shots[U]["blank"]
    times, trial = signs.trials(WIDTH, N, shift)
    energy = float(
        pi * ((signs.ORIGIN + times / N) @ signs.read(N, blank, trial["agree"])) / N
    )
    outputs = {}
    for name, radii in PROFILES.items():
        readings = []
        for w in (U, V):
            agreement = sum(
                weight * shots[d]["marked"]["agreement"]
                for r in radii
                for d, weight in draws(w, r)
            ) / len(radii)
            power = len(radii) * pi / 2 * float(signs.read(N, blank, agreement))
            readings.append(dict(w=w, agreement=agreement, power=power))
        inner = (readings[0]["power"] - readings[1]["power"]) / (1 / U - 1 / V)
        outputs[name] = dict(radii=radii, readings=readings, inferred_inner=inner)
    return dict(
        shift=shift,
        energy_per_copy=energy,
        stops=[int(times[0]), int(times[-1])],
        shots=[dict(distance=d, **shot) for d, shot in shots.items()],
        profiles=outputs,
    )


def report():
    return dict(
        scope="Supplied radial settings. Expectations from fresh colour guide trials.",
        N=N,
        width=WIDTH,
        runs=[run(k / 160) for k in (0, 1)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
