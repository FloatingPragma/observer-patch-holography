"""Recover a rest projection from five readings and the tensor from ten."""

from itertools import product
from math import pi
from pathlib import Path
import json
import numpy as np
import sympy as sp
from . import diamond_frames as d, null_beam as n

OUT = Path(__file__).with_suffix(".json")
RADIUS = 1 / 32
REST = [1, 0, 0, 0]
TETRA = [list(w) for w in product((1, -1), repeat=3) if np.prod(w) == 1]
AXIAL = [[s * int(i == j) for i in range(3)] for j in (0, 2, 1) for s in (1, -1)]
MOVING = (
    [REST]
    + [[2, *w] for w in TETRA]
    + [[sp.Rational(5, 4), *(sp.Rational(3, 4) * x for x in w)] for w in AXIAL]
)
PENCILS = (
    [REST]
    + [[1, *(x / sp.sqrt(3) for x in w)] for w in TETRA]
    + [[1, *w] for w in AXIAL]
)


def inverse(settings):
    rows = d.design(settings[:10])
    if settings is PENCILS:
        rows[1:, :] = 30 * rows[1:, :]
    g = d.pack(d.METRIC)
    to_einstein = (30 * sp.eye(10) - 12 * g * g.T) * rows.inv()
    return sp.simplify(to_einstein)


def projections(calibration, wave, axis, settings, grid):
    gain = np.array(calibration["gain_coefficients"])
    frame = np.array(calibration["flat_frame"])
    center = np.array(calibration["point"])
    trials = []
    for u in np.asarray(settings, dtype=float):
        delta = RADIUS * (u @ frame)
        early, late = [
            n.displacement(gain, axis, 2 * wave.imag, grid, center + s * delta)
            for s in (-1, 1)
        ]
        change = float((early * n.SIGN) @ late)
        # The driven profiles are smooth. Read them separately, never the
        # unsmeared reference two-point function at null separation.
        trial = dict(flat_drive_contrast=change, gradient=-change / (2 * RADIUS**2))
        if settings is MOVING:
            vacuum, lags = n.vacuum(wave, grid, 2 * delta)
            trial.update(
                vacuum=vacuum,
                used_lags=lags,
                tip_power=change / (32 * pi * pi * RADIUS**4 * vacuum),
            )
        trials.append(trial)
    return trials


def reconstruct(rows, settings):
    matrix = inverse(settings)
    power = np.array(
        [r["tip_power" if settings is MOVING else "gradient"] for r in rows]
    )
    h = power[:10].copy()
    # Matter-side trace vanishes on these signed contrasts, so compare H=T/30.
    h[: 10 if settings is MOVING else 1] /= 30
    tensor = np.asarray(matrix, dtype=float) @ h
    held = sp.simplify(d.design(settings[10:]) * d.design(settings[:10]).inv())
    hold = np.asarray(held, dtype=float) @ power[:10]
    return dict(
        input_powers=power.tolist(),
        tensor=tensor.tolist(),
        held_prediction=hold[0],
        held_power=power[10],
        held_weights=[str(x) for x in held],
        held_error_gain=str(1 + sum(abs(x) for x in held)),
        rest_weights=[str(x) for x in matrix.row(0)[:5]],
        rest_weight_abs_sum=str(sum(abs(x) for x in matrix.row(0))),
    )


def report():
    calibration = json.loads(n.h.OUT.read_bytes())
    gain = np.asarray(calibration["gain_coefficients"])
    star = gain @ np.array(calibration["point"])
    w = n.GUIDE.ordered(n.GUIDE.tapes(n.HORIZON))
    axis = np.array(calibration["flat_frame"])[1, 1:]
    runs = []
    for grid in n.RESOLUTIONS:
        rows = projections(calibration, w, axis, MOVING, grid)
        runs.append(dict(grid=grid, readings=rows, decode=reconstruct(rows, MOVING)))
    rays = projections(calibration, w, axis, PENCILS, max(n.RESOLUTIONS))

    # Pair two counterdirected launches on each transverse axis. Their
    # difference vanishes in the five pilot settings, including at finite N.
    def pair(axis):
        return np.mean(
            [
                [
                    r["tip_power"]
                    for r in projections(
                        calibration, w, s * axis, MOVING, max(n.RESOLUTIONS)
                    )
                ]
                for s in (-1, 1)
            ],
            axis=0,
        )

    control = pair(axis) - pair(np.array(calibration["flat_frame"])[2, 1:])
    return dict(
        control_xy=control.tolist(),
        group=calibration["group"],
        manifest_sha256=calibration["manifest_sha256"],
        scope="Flat signed field projections in units of A_star^4. Physical volume and light calibrations open.",
        radius=RADIUS,
        A_star_fourth=star**4,
        components=[str(i) + str(j) for i, j in d.ENTRIES],
        tetra=TETRA,
        axial=AXIAL,
        diamonds=runs,
        pencils=dict(readings=rays, decode=reconstruct(rays, PENCILS)),
        measured_geometry=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
