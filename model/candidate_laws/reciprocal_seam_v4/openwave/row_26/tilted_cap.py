"""Conformal scalar preparation on two tilted caps, unit de Sitter radius."""

from pathlib import Path
from math import sqrt, pi
import json

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import harmonic_stress as h

OUT = Path(__file__).with_suffix(".json")
SPEED = 3 / 5


def cap(calibration, a, v):
    if not 0 < a < 1 or not -1 < v < 1 or a * a + v * v >= 1:
        raise ValueError("the tips must lie inside the expanding chart")
    frame = np.asarray(calibration["flat_frame"])
    origin = np.asarray(calibration["point"])
    star = origin @ np.asarray(calibration["gain_coefficients"])
    gamma = 1 / sqrt(1 - v * v)
    u = (gamma * a) ** 2
    m = star * sqrt(1 - a * a) / (1 - u)
    flat_speed = v / sqrt(1 - a * a)
    radius = a * star / sqrt(1 - u)
    shift = flat_speed * u * m
    times = m * (1 + gamma * a * np.array([-1, 1]))
    # Original coordinates, using the tetrad prior to its common proper gain.
    points = np.stack(
        [
            origin
            + (times - star)[:, None] * frame[0]
            + ((times - m) * flat_speed + shift)[:, None] * frame[axis]
            for axis in (1, 2)
        ]
    )
    widths = np.linalg.norm(points[:, :, 1:], axis=-1)
    low, high = np.min(points[:, :, 0] - widths), np.max(points[:, :, 0] + widths)
    wall = min(low - 0.25, 0.75 - high)
    return dict(
        radius=a,
        speed=v,
        flat_speed=flat_speed,
        flat_centre=m,
        flat_radius=radius,
        offset=shift,
        original_tips=points,
        delay_extrema=[low, high],
        plateau_margin=wall,
        in_plateau=bool(wall > 0),
    )


def slopes(domain):
    if not domain["in_plateau"]:
        raise ValueError("outside the common preparation")
    a, v = domain["radius"], domain["speed"]
    m, r = domain["flat_centre"], domain["flat_radius"]
    u = a * a / (1 - v * v)
    # Half x minus y, with the radius of the two balls fixed.
    common = pi**2 * m * r**4 * v**2 / (1 - a * a - v * v)
    bulk = 8 * common * (4 * u - 1) / 45
    edge = 4 * common * (1 + 5 * u) / 9
    isotropic = 4 * pi**2 * r * r * m / 3
    return dict(
        weighted_stress_xy=[bulk, -bulk],
        rim_xy=[isotropic + edge, isotropic - edge],
        entropy_xy=[isotropic + edge + bulk, isotropic - edge - bulk],
        half_bulk=bulk,
        half_rim=edge,
        half_entropy=bulk + edge,
        conditional_eta_area=-bulk,
        rim_omitted_eta_area=-(bulk + edge),
    )


def matched(c):
    """Match the integrated unknown stress independently of the pressure reading."""
    a = 1 / 8
    star = np.dot(c["point"], c["gain_coefficients"])
    q = sqrt(1 - a * a)

    def panel(s, axis):
        direction = (1, -1)[axis]
        d = cap(c, a, sqrt(s / (1 + s)))
        f = slopes(d)

        def radial(r):
            u = (1 + s) * r * r
            z = r * r * star**2 / (1 - u) ** 2
            return 4 * pi * star * z * (1 + direction * s * z * (1 + 5 * u) / 3)

        rim = radial(a) * q
        volume = quad(radial, 0, a, epsabs=1e-16)[0]
        return dict(
            s=s,
            v=d["speed"],
            aperture_margin=d["plateau_margin"],
            V=volume,
            B=rim,
            H=3 * q * volume / a - rim,
            bulk=f["weighted_stress_xy"][axis],
        )

    x = panel(0.54, 0)

    def gap(s):
        return panel(s, 1)["H"] - x["H"]

    bracket = [0.59, 0.62]
    y = panel(brentq(gap, *bracket, xtol=1e-14), 1)
    return dict(
        radius=a,
        x=x,
        y=y,
        y_bracket=bracket,
        gaps=[gap(s) for s in bracket],
        unmatched_gap=gap(x["s"]),
        stress_y_minus_x=y["bulk"] - x["bulk"],
        area_eta_y_minus_x_if_einstein=x["bulk"] - y["bulk"],
        stationarity_per_c0_y_minus_x=-6 * pi * q * (y["V"] - x["V"]) / a,
    )


def report():
    c = json.loads(h.OUT.read_bytes())
    comparisons = []
    for a, v in [
        (1 / 8, 0),
        (1 / 16, SPEED),
        (1 / 8, SPEED),
        (1 / 6, SPEED),
        (1 / 8, -SPEED),
        (2 / 5, SPEED),
    ]:
        domain = cap(c, a, v)
        comparisons.append(
            dict(**domain, forecast=slopes(domain) if domain["in_plateau"] else None)
        )
    return dict(
        group=c["group"],
        manifest_sha256=c["manifest_sha256"],
        calibration=h.OUT.name,
        chart_centre=c["point"],
        field=c["field"],
        scope="Conditional unit de Sitter cap, ideal scalar first variations.",
        comparisons=comparisons,
        matched=matched(c),
        measured_area=None,
        measured_entropy=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False, default=lambda x: x.tolist()))
