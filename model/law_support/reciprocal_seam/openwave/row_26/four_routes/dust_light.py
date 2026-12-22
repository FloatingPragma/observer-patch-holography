"""A held off-axis light and echo test on the earlier ten-frame dust comparison."""

from fractions import Fraction
from hashlib import sha256
import json
from math import acos, asin, hypot, pi, sin, sqrt
from pathlib import Path

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from ..signed_loop import require

DUST = (
    Path(__file__).resolve().parents[4]
    / "interval_echo_published_records/spherical_dust"
)
RADIUS = 12.0
BEACON_ANGLE = 2 * acos(0.5)


def half_integrals(mu, closest):
    # u = closest/r and w = sqrt(1-u) remove the turning-point singularity.
    a = 2 * mu / closest
    end = sqrt(1 - closest / RADIUS)

    def angle(w):
        u = 1 - w * w
        return 2 / sqrt(1 + u - a * (1 + u + u * u))

    def time(w):
        u = 1 - w * w
        return angle(w) * closest * sqrt(1 - a) / (u * u * (1 - a * u))

    return tuple(quad(f, 0, end, epsabs=1e-12, epsrel=1e-12)[0] for f in (angle, time))


def ray(mu, separation=BEACON_ANGLE):
    closest = brentq(
        lambda r: 2 * half_integrals(mu, r)[0] - separation, 4, 10, xtol=1e-13
    )
    phi, travel = half_integrals(mu, closest)
    impact = closest / sqrt(1 - 2 * mu / closest)
    gain = sqrt(1 - 2 * mu / RADIUS)
    bearing = asin(impact * gain / RADIUS)
    bending = 2 * phi + 2 * bearing - pi
    clock = 4 * gain * travel

    # Propagate using the original free-fall carrier Hamiltonian
    # H = v p_r + sqrt(p_r^2 + L^2/r^2), with local static time read separately.
    def motion(t, state):
        r, p, _, _ = state
        v = -sqrt(2 * mu / r)
        f = 1 - v * v
        norm = hypot(p, impact / r)
        dr = v + p / norm
        dp = v * p / (2 * r) + impact**2 / (norm * r**3)
        return (dr, dp, impact / (norm * r * r), 1 + v * dr / f)

    def arrives(t, state):
        return state[0] - RADIUS

    arrives.terminal = True
    arrives.direction = 1
    v0 = -sqrt(2 * mu / closest)
    sol = solve_ivp(
        motion,
        (0, 60),
        (closest, -v0 / (1 - v0 * v0), 0, 0),
        events=arrives,
        method="DOP853",
        rtol=2e-13,
        atol=2e-14,
        max_step=0.25,
    )
    require(len(sol.y_events[0]) == 1, "Light path missed the held beacon")
    r, p, phi_native, t_native = sol.y_events[0][0]
    energy = -sqrt(2 * mu / r) * p + hypot(p, impact / r)
    bearing_native = asin(impact * gain / (RADIUS * energy))
    alpha_native = 2 * phi_native + 2 * bearing_native - pi
    clock_native = 4 * gain * t_native
    require(
        abs(clock_native - clock) < 1e-8
        and abs(alpha_native - bending) < 1e-10
        and abs(2 * phi_native - separation) < 1e-10,
        "Carrier and static optical surveys differ",
    )
    return {
        "closest_areal_radius": closest,
        "static_local_bearing": bearing_native,
        "bend_radians": alpha_native,
        "round_trip_proper_time": clock_native,
        "quadrature_bend": bending,
        "quadrature_round_trip": clock,
    }


def free_release(mu, radius, mass):
    """Stop holding a probe at the surveyed radius and timestamp its short arc."""
    v0 = -sqrt(2 * mu / radius)
    p0 = -mass * v0 / sqrt(1 - v0 * v0)

    def motion(tau, state):
        r, p = state
        v = -sqrt(2 * mu / r)
        norm = hypot(p, mass)
        return ((v * norm + p) / mass, v * p * norm / (2 * r * mass))

    h = 1 / 16
    solve = solve_ivp(
        motion,
        (0, h),
        (radius, p0),
        t_eval=[h / 2, h],
        rtol=2e-13,
        atol=2e-14,
        method="DOP853",
    )
    require(solve.success, "Held material failed to reach its second clock appointment")
    radii = solve.y[0].tolist()
    a1 = 2 * (radii[1] - radius) / h**2
    a2 = 2 * (radii[0] - radius) / (h / 2) ** 2
    accel = (4 * a2 - a1) / 3
    require(
        abs(accel + mu / radius**2) < 1e-8,
        "Independent clocked release missed the predicted pull",
    )
    return {
        "mass": mass,
        "initial_radius": radius,
        "proper_appointments": [h / 2, h],
        "surveyed_radii": radii,
        "inferred_acceleration": accel,
    }


def compare():
    src = DUST / "exterior_reader.json"
    raw = src.read_bytes()
    old = json.loads(raw)
    observed = {}
    for name, counts in old["ordinary_and_collar_counts"].items():
        mass = sum(map(Fraction, counts))
        # This posted shell gain belongs exclusively to the published spherical
        # construction. The independently read ordinary clocks forecast held rays.
        observed[name] = ray(float(mass / 4))
    blank = observed["blank"]["round_trip_proper_time"]
    require(
        abs(blank - 4 * RADIUS * sin(BEACON_ANGLE / 2)) < 1e-10
        and abs(observed["blank"]["bend_radians"]) < 1e-10,
        "Failed flat chord",
    )
    for reading in observed.values():
        reading["excess_round_trip"] = reading["round_trip_proper_time"] - blank
    held_mu = float(sum(map(Fraction, old["ordinary_and_collar_counts"]["held"])) / 4)
    drops = [free_release(held_mu, r, m) for m in (1, 3) for r in (2, 4)]
    require(
        abs(drops[0]["inferred_acceleration"] / drops[1]["inferred_acceleration"] - 4)
        < 1e-6
        and abs(drops[0]["inferred_acceleration"] - drops[2]["inferred_acceleration"])
        < 1e-9,
        "Different mass or radius scaling",
    )
    forecast = ray(old["held_forecasts_from_ordinary"]["mu_from_clock_spacing"]["mu"])
    require(
        abs(observed["held"]["bend_radians"] - forecast["bend_radians"]) < 1e-9
        and abs(
            observed["held"]["round_trip_proper_time"]
            - forecast["round_trip_proper_time"]
        )
        < 1e-8,
        "Ordinary-clock calibration fails to forecast the held optics",
    )
    require(
        0 < observed["ordinary"]["bend_radians"] < observed["held"]["bend_radians"]
        and 0
        < observed["ordinary"]["excess_round_trip"]
        < observed["held"]["excess_round_trip"],
        "Missing monotone held effect",
    )
    return {
        "prior_exterior_receipt_sha256": sha256(raw).hexdigest(),
        "radius": RADIUS,
        "fixed_beacon_separation_radians": BEACON_ANGLE,
        "readouts": observed,
        "held_source_timed_free_releases": drops,
        "held_forecast_from_ordinary_clock": forecast,
        "scope": "Declared spherical dust carrier and local clocks; synthetic readings in its units.",
    }
