"""Scalar source, interval response and a control with changed local clocks."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import current_ball as source

OUT = Path(__file__).with_suffix(".json")
RAYS = OUT.parent.parent / "row_28" / "ten_rays.json"
REFERENCE = np.array([source.M0, 0, 0, 0])
SIZES = (None, 128, 256)
CONTROL = 0.01


def profile(x, n=None):
    if n is None:
        return source.profiles(x[0], x[1:])
    return source.mesh(x[0], x[1:], n)


def excess(x, y, n=None):
    a, b = profile(x, n), profile(y, n)
    return a[:-1] @ b[:-1] - a[-1] * b[-1]


def paired(vacuum, directions, step, n, coefficient):
    """Derivative of the symmetric pair sum divided by its vacuum value."""
    y = REFERENCE + step * directions[:, None, :] * np.array([1.0, -1.0])[None, :, None]
    delta = y - REFERENCE
    square = np.sum(delta[..., 1:] ** 2, axis=2) - delta[..., 0] ** 2
    p = np.sum(delta[..., 1:] ** 2, axis=2) / 3 + delta[..., 0] ** 2
    k = np.array([[excess(REFERENCE, x, n) for x in row] for row in y])
    change = vacuum * (4 * pi**2 * square * k + coefficient * p)
    return change.sum(axis=1) / vacuum.sum(axis=1)


def panel(rows, directions, step, n, coefficient):
    # Affine gain interpolation of the two recorded contact forecasts.
    centre = rows.mean(axis=1, keepdims=True)
    values = []
    for scale in (1, 0.5, 0.25):
        vacuum = (centre + scale * (rows - centre)) / scale**2
        values.append(paired(vacuum, directions, scale * step, n, coefficient))

    def infer(a, b, e):
        y = (16 * b - a) / (3 * e**2)
        lam = 1.5 * y[7] - 0.75 * y[0]
        return lam, y[0] - lam, y

    lam, offset, y = infer(values[0], values[1], step)
    held = infer(values[1], values[2], step / 2)[2]
    z = np.sum(directions[:, 1:] ** 2, axis=1)
    error = max(
        np.max(abs(v - lam * (1 + z / 3) - offset * (1 - z))) for v in (y, held)
    )
    if error > 1e-9:
        raise ValueError("Held direction or resolution")
    return dict(
        inferred_gain_curvature=round(float(lam), 11) + 0.0,
        inferred_contact_offset=round(float(offset), 11) + 0.0,
        first_step_temporal_axial_joint=np.round(values[0][[0, 1, 7]], 11).tolist(),
    )


def lapse(y):
    return sqrt(1 - y * y)


def quadratic(y):
    q = lapse(y)
    return source.M0**2 * ((1 / q - 1) ** 2 + y * y / (3 * q * q))


def demanded(y):
    q = lapse(y)
    return pi * (q**-4 - q) / 240


def area_slope(a, b):
    """First variation with fixed proper volume on the centred static slice."""
    integral = quad(lambda y: y * y * b(y) / lapse(y), 0, a)[0]
    return -8 * pi * a * a * b(a) + 24 * pi * lapse(a) * integral / a


def cap(a):
    entropy = source.cap(a)["flat_stress"]
    response = area_slope(a, quadratic)
    if abs(area_slope(a, demanded) + entropy) > 1e-12:
        raise ValueError("Area response")
    return dict(
        reference_areal_radius=a,
        field_slope=round(entropy, 11),
        area_per_quadratic_gain=round(response, 11),
        required_eta_times_quadratic_gain=round(-entropy / response, 11),
        required_eta_times_mean_gain_slope=round(demanded(a), 11),
    )


def report():
    rows = json.loads(RAYS.read_bytes())
    directions = np.asarray(rows["directions"])
    e = rows["step"]
    if not np.array_equal(rows["reference"], REFERENCE):
        raise ValueError("Different probe centre")
    # Include A=m in addition to the two measured affine gain controls.
    temporal = source.M0 * (source.M0 + e * np.array([1.0, -1.0]))
    centred = temporal / (
        e**2 * (np.sum(directions[:, 1:] ** 2, axis=1, keepdims=True) - 1)
    )
    panels = {
        "centred": centred,
        **{k: np.asarray(v["readings"]) for k, v in rows["fields"].items()},
    }
    predictions = {}
    for n in SIZES:
        readings = {}
        for lam in (0.0, CONTROL):
            values = [panel(v, directions, e, n, lam) for v in panels.values()]
            if any(v != values[0] for v in values[1:]):
                raise ValueError("Dependence on the fixed affine calibration")
            readings[str(lam)] = values[0]
        predictions["ideal" if n is None else str(n)] = readings
    return dict(
        scope="Conditional normalized covariance at fixed cuts, L=1",
        source_group=rows["group"],
        manifest_sha256=rows["manifest_sha256"],
        ten_rays_sha256=sha256(RAYS.read_bytes()).hexdigest(),
        gain_panels=list(panels),
        steps=[e, e / 2, e / 4],
        directions=len(directions),
        held_error_below=1e-9,
        forecasts=predictions,
        centred_caps=[cap(a) for a in source.CAPS],
        proper_area_observation=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
