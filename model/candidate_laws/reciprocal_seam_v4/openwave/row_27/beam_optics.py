"""Conditional optical predictions from signed scalar profiles, unit curvature length."""

import json
from pathlib import Path
import numpy as np

from ..row_26 import null_beam

OUT = Path(__file__).with_suffix(".json")
DISTANCES = (1 / 16, 1 / 8)
SPEED = 3 / 5


def weight(length, orientation=1):
    """First variation of a point pencil, increasing or decreasing A."""
    if not (0 < length < 1 and orientation in (1, -1)):
        raise ValueError("need an oriented affine length in the patch")
    return (
        length**2
        * (10 - 10 * orientation * length + 3 * length**2)
        / (60 * (1 - orientation * length) ** 4)
    )


def record(data):
    # Use the central unboosted reading. Reserve the two moving frames.
    calibration = json.loads(null_beam.h.OUT.read_bytes())
    if (
        data["group"] != calibration["group"]
        or data["manifest_sha256"] != calibration["manifest_sha256"]
    ):
        raise ValueError("different patch")
    rest = next(p for p in data["arms"] if p["speed"] == 0)
    gain = np.array(calibration["gain_coefficients"])
    star = float(gain @ np.array(calibration["point"]))
    radius = rest["flat_radius"]
    strength = [-p["contrast"][0][1] / (2 * radius**2) for p in rest["profiles"]]
    rho = star**4 * strength[-1]
    frame = np.array(calibration["flat_frame"])
    return strength, star, rho, frame


def panel(length, star, rho, frame):
    # All orientations. The largest original m+r change is at most twice dm.
    reach = (
        2 * star * length / (1 - length) * (frame[0, 0] + np.linalg.norm(frame[0, 1:]))
    )
    if reach >= 0.25:
        raise ValueError("outside guaranteed pulse support")
    j = weight(length)
    return dict(
        affine_length=length,
        delay_radius_bound=reach,
        weight=j,
        co=0.0,
        transverse=-rho * j,
        counter=-4 * rho * j,
        counter_frozen_density=-4 * rho * length**2 / 6,
        counter_reversed_A=-4 * rho * weight(length, -1),
    )


def report():
    data = json.loads(null_beam.OUT.read_bytes())
    strength, star, rho, frame = record(data)
    c = [rho * (1 - v) / (30 * (1 + v)) for v in (0, SPEED, -SPEED)]
    short, long = [panel(length, star, rho, frame) for length in DISTANCES]
    # Differences of log-area slopes at two distances, co minus counter.
    factor = 30 * (1 - SPEED * SPEED) / SPEED
    return dict(
        group=data["group"],
        manifest_sha256=data["manifest_sha256"],
        scope="Conformal null source. Predicted first variations per kappa, no measured optical geometry.",
        calibration=null_beam.OUT.name,
        compared_sweeps_per_delay=list(null_beam.RESOLUTIONS),
        strength=strength,
        A_star=star,
        central_source=rho,
        diamond_speeds=[0, SPEED, -SPEED],
        diamond_coefficients=c,
        pencils=[short, long],
        optical_difference=short["counter"] - long["counter"],
        diamond_difference=c[2] - c[1],
        transfer=factor * (long["weight"] - short["weight"]),
        frozen_transfer=factor * (DISTANCES[1] ** 2 - DISTANCES[0] ** 2) / 6,
        observed_optics=None,
        observed_diamonds=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
