"""Geometry of an optional completion, evaluated separately from the simulator."""

import json
from math import acos, cos, log, pi, sin
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ....unison_reply import packet
from ..refinement import chart
from . import radial, seats, sky

OUT = Path(__file__).with_suffix(".json")
H = radial.patch(radial.BETA)["H"]
L = 0.005


def clearances(info):
    points = sky.directions(info)
    _, vertices = chart.bearings(info)
    axis = points[120 + sky.HOME]
    # Euclidean distance after projecting the spatial 3-sphere to
    # areal coordinates is a lower bound on proper distance.
    other = np.delete(points[120:], sky.HOME, axis=0)
    nearest = np.maximum(0, other @ axis)
    gap = {
        "horizon": acos(H * radial.R) / H,
        "hands": radial.R * np.sqrt(1 - nearest**2).min(),
        "contacts": radial.R * np.linalg.norm(points[:120] - axis, axis=1).min(),
        "vertices": radial.R * np.linalg.norm(vertices - axis, axis=1).min(),
    }
    if min(gap.values()) <= 2 * L:
        raise ValueError("deformation reaches an instrument")
    return gap


def factors(radius, h=H):
    """Unit λ variation. λ has dimensions of inverse length squared."""
    if h < 0 or radius <= 0 or h * radius >= pi / 2:
        raise ValueError("need a ball in the open hemisphere")

    def s(r):
        return sin(h * r) / h if h else r

    def weight(r):
        # Stable difference of cosines, also valid at h=0.
        return 2 * s((radius + r) / 2) * s((radius - r) / 2) / s(radius)

    def integrate(fn):
        return quad(fn, 0, radius, epsabs=0, epsrel=1e-12)[0]

    a = s(radius)
    i2, i4 = (integrate(lambda r: s(r) ** j) for j in (2, 4))
    f = (16 * pi / 3) * (a**4 - 3 * cos(h * radius) / a * i4)
    j = (8 * pi / 3) * (3 * i4 - a * a * i2)
    flux = integrate(
        lambda r: 4 * pi * s(r) ** 2 * weight(r) * (8 - 20 / 3 * (h * s(r)) ** 2)
    )
    if min(f, j) <= 0 or abs(flux / f - 1) > 1e-11:
        raise ValueError("first variation")
    return dict(
        radius=radius,
        area_at_fixed_volume=-f,
        volume_at_fixed_radius=-j,
        weighted_curvature=flux,
        transverse_log_rate=-a * a,
        contraction_per_area=j / f,
        small_ball_ratio=3 * j / (radius * f),
    )


def report():
    cases = dict(seats.load())
    info = cases[seats.ARMS[0]][0]
    data = factors(L)
    # An implication of stationarity in this family, never an input to a fit.
    alpha_eta = (log(3) / 2) / -data["area_at_fixed_volume"]
    return dict(
        receipt=packet.digest(seats.BOOK),
        home=sky.HOME,
        H=H,
        clearance_lower_bounds=clearances(info),
        variations_per_lambda=[data, factors(L / 2), factors(L / 4)],
        conditional_eta_times_derivative_per_q=dict(
            amplitude=alpha_eta,
            area_at_fixed_volume=alpha_eta * data["area_at_fixed_volume"],
            volume_at_fixed_radius=alpha_eta * data["volume_at_fixed_radius"],
            transverse_log_rate=alpha_eta * data["transverse_log_rate"],
            normal_Einstein_at_home=8 * alpha_eta,
        ),
    )


if __name__ == "__main__":
    data = report()
    print(data["clearance_lower_bounds"], data["variations_per_lambda"][0])
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
