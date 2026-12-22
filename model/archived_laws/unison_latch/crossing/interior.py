"""Conditional static Einstein interiors for the two 8–18 endpoint readings."""

import json
from hashlib import sha256
from math import acos, asin, asinh, cos, cosh, hypot, sin, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import roots_legendre

HERE = Path(__file__).parent
OUTPUT = HERE / "interior.json"


def budget(C, radius, chord, duration):
    """Least wall time in the extremal interior, including the flat limit."""
    if C == 0:
        return hypot(chord, duration)
    H = sqrt(C) / radius
    k = H / sqrt(1 - C)
    return 2 * asinh(k * hypot(chord / 2, sinh(H * duration / 2) / H)) / k


def threshold(lengths, durations):
    """Opposite wall offsets cancel. Enclose the zero by a sign check."""
    R, L = lengths["radius"], lengths["chord"]

    def residual(C):
        return sum(budget(C, R, L, d) for d in durations) - 2

    if residual(0) <= 0:
        return 0.0
    root = brentq(residual, 0.0, 1 - 1e-8, xtol=1e-14)
    if not residual(root - 1e-10) > 0 > residual(root + 1e-10):
        raise ValueError("unresolved compactness threshold")
    return root


def profile(R, k, q):
    """Use r = sin(chi)/H and lapse A + B cos(chi)."""
    S = hypot(1, k * R)
    if not (k > 0 and 0 <= q < 1 / S):
        raise ValueError("areal radius must increase out to the wall")
    H = k * sqrt(1 - q**2) / (S - q)
    B = (S - q) / (1 - q**2)
    return H, q * B, B, acos((1 - q * S) / (S - q))


def flight(R, q, params, quadrature):
    """Proper time, wall time and angle of a symmetric timelike geodesic."""
    k, fraction, J = params
    H, A, B, wall = profile(R, k, q)
    start = fraction * wall
    lapse = A + B * cos(start)
    momentum = (J * H) ** 2
    energy = lapse * sqrt(1 + momentum / sin(start) ** 2)

    # Remove the square-root singularity at the turning point.
    nodes, weights = quadrature
    x = (1 + nodes) / 2
    delta = (wall - start) * x**2
    s2 = np.sin(start + delta) ** 2
    N = A + B * np.cos(start + delta)
    # E²/N² - 1 - (J H / sin chi)² vanishes at start. Subtract
    # that zero using trigonometric differences to avoid cancellation.
    diff = (lapse + N) * B * 2 * np.sin(start + delta / 2) * np.sin(delta / 2)
    radial = energy**2 * diff / (lapse * N) ** 2 + (
        momentum * np.sin(2 * start + delta) * np.sin(delta) / (s2 * sin(start) ** 2)
    )
    ds = (wall - start) * x * weights / (H * np.sqrt(radial))
    return 2 * np.array([ds.sum(), ds @ (energy / N**2), ds @ (J * H**2 / s2)])


def examples(lengths):
    """Fit only the two unit durations. Reserve the light and centre readings."""
    R, L = lengths["radius"], lengths["chord"]
    theta = 2 * asin(L / (2 * R))
    target = np.array([1, 1, theta])
    C = threshold(lengths, [1, 1])
    H = sqrt(C) / R
    r0 = R * cos(theta / 2) / cosh(H / 2)
    initial = np.array(
        [
            H / sqrt(1 - C),
            asin(H * r0) / asin(H * R),
            H * R**2 * sin(theta) / sinh(H),
        ]
    )
    q = 0.1
    nodes = roots_legendre(64)
    fit = least_squares(
        lambda p: flight(R, q, p, nodes) - target,
        initial,
        bounds=([0.1, 0.01, 0.01], [0.999 * sqrt(q**-2 - 1) / R, 0.99, 20]),
        gtol=1e-13,
        xtol=1e-13,
    )
    if not fit.success:
        raise ValueError("no second geodesic fit")

    def describe(shape, params):
        k, fraction, J = map(float, params)
        H, A, B, wall = profile(R, k, shape)
        check = flight(R, shape, params, roots_legendre(128))
        if not np.max(abs(check - target)) < 1e-10:
            raise ValueError("geodesic misses the measured endpoints")
        return dict(
            q=shape,
            k=k,
            compactness=(H * R) ** 2,
            wall_pressure_over_density=2 * A / 3 - 1,
            turning_radius=sin(fraction * wall) / H,
            angular_momentum=J,
            proper_time_wall_time_angle=check.tolist(),
            predicted=dict(
                echo_8_18_8=4 * asinh(k * L / 2) / k,
                antipodal_null=2 * asinh(k * R) / k,
                centre_ticks_per_wall_tick=A + B,
            ),
        )

    return [describe(0.0, initial), describe(q, fit.x)]


def report():
    data = {p: (HERE / p).read_bytes() for p in ("read.json", "ruler.json")}
    hashes = {p: sha256(blob).hexdigest() for p, blob in data.items()}
    read, ruler = json.loads(data["read.json"]), json.loads(data["ruler.json"])
    if (
        read["ruler"] != hashes["ruler.json"]
        or ruler["arm"] != ["random", 0, 0, 202612743, None]
        or ruler["gains_8_18"] != [-1, 0]
    ):
        raise ValueError("different crossing or ruler")
    lo, hi = zip(*(read["durations"][a] for a in ("8", "18")), strict=True)
    if not (0 <= min(lo) and max(lo) <= 1 <= min(hi)):
        raise ValueError("unit duration outside the two measured intervals")
    lower, upper = ruler["lower"], ruler["upper"]
    return dict(
        status="conditional static endpoint comparison on Unison Latch",
        inputs_sha256=hashes,
        duration_intervals=read["durations"],
        compactness_floor_no_hands=threshold(lower, [0, 0]),
        compactness_floor_range=[threshold(lower, lo), threshold(upper, hi)],
        unit_duration_examples=examples(ruler["lengths_per_period"]),
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
