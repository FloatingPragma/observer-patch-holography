"""Local release from two passing tracks. All geometries here are controls."""

import json
from math import atan2, cos, exp, log, sin, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

OUT = Path(__file__).with_suffix(".json")
RADII = (0.20, 0.25, 0.40, 0.50)
DIRECTIONS = (3 / 5, -4 / 5, 4 / 5)
CHARTS = ("static", "radial_change", "both", "lapse_only", "wave")
STEP = 0.001
HALF_WIDTH = 0.0001
HALF_ANGLE = 0.001


def chart(time, x, drive, kind):
    """N, F and the T and x derivatives of log N, log sqrt F respectively."""
    if kind not in CHARTS:
        raise ValueError(kind)
    mass = drive if kind in ("static", "both") else 0
    q = 1 - x**2 - 2 * mass / x
    radial = (-x + mass / x**2) / q
    n, p = 0, 0
    nt, pt, nx, px = 0, 0, radial, radial
    if kind in ("radial_change", "both"):
        pt = -drive / (DIRECTIONS[0] * x**2)
        p = time * pt
        px -= 2 * p / x
    if kind in ("both", "lapse_only"):
        nt = 0.7
        n = nt * time
    if kind == "wave":
        n = drive * (0.12 + sin(9 * x))
        nx += 9 * drive * cos(9 * x)
        p = 0.7 * drive * cos(6 * x)
        px -= 4.2 * drive * sin(6 * x)
    return sqrt(q) * exp(n), q * exp(2 * p), nt, nx, pt, px


def tangent(x, drive, kind, direction):
    """Unit local frequency, common positive azimuth orientation."""
    if not 0 < abs(direction) < 1:
        raise ValueError("need a nonradial crossing away from a turning point")
    n, f, *_ = chart(0, x, drive, kind)
    return np.array([1 / n, sqrt(f) * direction, sqrt(1 - direction**2) / x])


def geodesic(x, time, velocity, drive, kind):
    """Affine tangent derivative by direct Christoffel contractions."""
    n, f, nt, nx, pt, px = chart(time, x, drive, kind)
    a, b, w = velocity
    return np.array(
        [
            -nt * a**2 - 2 * nx * a * b + pt * b**2 / (f * n**2),
            -f * n**2 * nx * a**2 + 2 * pt * a * b + px * b**2 + f * x * w**2,
            -2 * b * w / x,
        ]
    )


def observe(x, drive, kind, direction, h=HALF_WIDTH):
    """Give just the bearings at three radii and the azimuth difference."""

    def rhs(r, point):
        time, _, a, b, w = point
        return np.r_[a, w, geodesic(r, time, (a, b, w), drive, kind)] / b

    def incidence(r, point):
        f = chart(point[0], r, drive, kind)[1]
        return atan2(r * point[4], point[3] / sqrt(f))

    start = np.r_[0.0, 0.0, tangent(x, drive, kind, direction)]
    ends = []
    for r in (x - h, x + h):
        trace = solve_ivp(rhs, (x, r), start, method="DOP853", rtol=2e-13, atol=1e-15)
        if not trace.success or min(trace.y[3] * direction) <= 0:
            raise ValueError("each track must be monotone locally")
        ends.append(trace.y[:, -1])
    return dict(
        theta=[
            incidence(x - h, ends[0]),
            incidence(x, start),
            incidence(x + h, ends[1]),
        ],
        azimuth=float(ends[1][1] - ends[0][1]),
    )


def slopes(x, record, h=HALF_WIDTH):
    lower, centre, upper = record["theta"]
    g = log((x + h) * sin(upper) / ((x - h) * sin(lower))) / (2 * h)
    return cos(centre), g, (2 * h * tan(centre) / record["azimuth"]) ** 2


def recover(first, second):
    c, g, scale = first
    d, j, _ = second
    if c == d:
        raise ValueError("distinct radial cosines required")
    intercept = (c * j - d * g) / (c - d)
    return scale * intercept, intercept, (g - j) / (c - d)


def grazing(x, drive, kind, angle=HALF_ANGLE):
    """Central launch tangent to x. Integrate in azimuth, retaining radial increments."""

    def rhs(_, point):
        time, dr, a, b, w = point
        return np.r_[a, b, geodesic(x + dr, time, (a, b, w), drive, kind)] / w

    n = chart(0, x, drive, kind)[0]
    start = np.array([0.0, 0.0, 1 / n, 0.0, 1 / x])
    samples = []
    for phi in (-angle, angle):
        trace = solve_ivp(rhs, (0, phi), start, method="DOP853", rtol=2e-13, atol=1e-15)
        if not trace.success:
            raise ValueError("incomplete grazing track")
        time, dr, _, b, w = trace.y[:, -1]
        f = chart(time, x + dr, drive, kind)[1]
        samples.append((float(dr), atan2((x + dr) * w, b / sqrt(f))))
    return samples


def turn_reading(x, samples, angle=HALF_ANGLE):
    (dr_minus, low), (dr_plus, high) = samples
    bend = (dr_plus + dr_minus) / angle**2
    bearing = (high - low) / (2 * angle)
    if bearing == 0 or bend == 0:
        raise ValueError("a simple turn is required")
    return bend**2 / (x * bearing**2) - bend


def comparison(x, kind, step=STEP, h=HALF_WIDTH, angle=HALF_ANGLE):
    def trial(drive):
        data = [slopes(x, observe(x, drive, kind, c, h), h) for c in DIRECTIONS]
        measured, intercept, slope = recover(*data[:2])
        c, g, _ = data[2]
        n = chart(0, x, drive, kind)[0]
        rest = geodesic(x, 0, (1 / n, 0, 0), drive, kind)[1]
        turn = turn_reading(x, grazing(x, drive, kind, angle), angle)
        return np.array([measured, data[0][1] * data[0][2], turn, -(x**2) * rest]), abs(
            g - (intercept + c * slope)
        )

    plus, ep = trial(step)
    minus, em = trial(-step)
    pair, single, turn, direct = (plus - minus) / (2 * step)
    return dict(
        two_rays=float(pair),
        grazing=float(turn),
        naive_one_ray=float(single),
        direct_release=float(direct),
        max_held_slope_error=max(ep, em),
    )


def report():
    return dict(
        scope="Conditional charts and synthetic incidences. No measured v4 geometry.",
        radial_cosines=DIRECTIONS,
        half_width=HALF_WIDTH,
        half_angle=HALF_ANGLE,
        sample_turn=grazing(RADII[0], STEP, "radial_change"),
        drive_step=STEP,
        sample_at_drive_step=[
            observe(RADII[0], STEP, "radial_change", c) for c in DIRECTIONS
        ],
        comparisons=[
            dict(x=x, charts={kind: comparison(x, kind) for kind in CHARTS})
            for x in RADII
        ],
        observed_release=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
