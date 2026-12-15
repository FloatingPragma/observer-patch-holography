"""A shell survey and the bend of a tangent ray on one rest section.

The scalar source supplies targets only. The five test charts are controls.
"""

import json
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from . import crossing_rays as rays
from .null_shell import moments, modes

OUT = Path(__file__).with_suffix(".json")
SOURCE = Path(__file__).with_name("pressure_balance.json")


def azimuthal(plus, minus, third, cosine):
    """Return J(0), K, p given J(z)=J(0)+2pz−Kz²."""
    if abs(cosine) >= 1:
        raise ValueError("an additional nonradial direction is required")
    radial, mixed, negative_k = modes(plus, minus, third, cosine)
    return radial - negative_k, -negative_k, mixed


def section(radii, weights, primitive, intercept, mean_mass):
    """H=∫ K d log r and J(0) at the quadrature nodes. Weights in x."""
    r, w, h, j = map(np.asarray, (radii, weights, primitive, intercept))
    if not (r.shape == w.shape == h.shape == j.shape and r.ndim == 1):
        raise ValueError("need one reading and weight per node")
    if not (np.all(r > 0) and np.all(w > 0) and r.size):
        raise ValueError("need positive radii and weights")
    c = (w.sum() * mean_mass + (w * r**3) @ h) / (w @ r**3)
    m = r**3 * (c - h)
    return m, r**3 * j - 2 * m


def track(r, drive, kind, step):
    """Azimuth is the independent variable. Read local radii and frequencies."""

    def rhs(_, y):
        time, dr, a, b, w = y
        return np.r_[a, b, rays.geodesic(r + dr, time, (a, b, w), drive, kind)] / w

    n = rays.chart(0, r, drive, kind)[0]
    start = np.array([0.0, 0.0, 1 / n, 0.0, 1 / r])
    bend = frequency = 0.0
    for phi in (-step, step):
        sol = solve_ivp(rhs, (0, phi), start, method="DOP853", rtol=2e-13, atol=1e-15)
        if not sol.success:
            raise ValueError("incomplete ray")
        time, dr, a, _, _ = sol.y[:, -1]
        bend += dr
        frequency += log(rays.chart(time, r + dr, drive, kind)[0] * a)
    return bend / step**2, frequency / step**2


def local(r, drive, kind, step):
    bend, frequency = track(r, drive, kind, step)
    by_clock = -r * bend * frequency / (bend + r * frequency)
    n, f = rays.chart(0, r, drive, kind)[:2]
    acceleration = rays.geodesic(r, 0, (1 / n, 0, 0), drive, kind)[1]
    # Volume integrand / (4π dx) where x = (1−r²)^(-1/2).
    volume = r * (1 - r**2) ** 1.5 / sqrt(f)
    return np.array([-bend, volume, by_clock, -(r**2) * acceleration])


def simulate(kind, u=0.25, v=0.375, count=8, drive=0.0001, step=0.001):
    width = moments(u, v)[0]
    nodes, weights = np.polynomial.legendre.leggauss(count)
    x = 1 / sqrt(1 - u * u) + (nodes + 1) * width / 2
    readings = []
    for r in np.sqrt(1 - x**-2):
        plus, minus = (local(r, d, kind, step) for d in (drive, -drive))
        readings.append((plus - minus) / (2 * drive))
    bend, shell, clock, probe = np.array(readings).T
    mean = weights / 2
    return {
        "chart": kind,
        "mean_negative_bend_change": float(mean @ bend),
        "normalized_shell_change": float(mean @ shell),
        "inferred_mean_release": float(mean @ (bend - 2 * shell)),
        "probe_mean_release": float(mean @ probe),
        "max_clock_error_at_nodes": float(max(abs(clock - probe))),
    }


def tangent_predictions(r, bend_change, mass):
    """Held bearing and log-frequency derivatives from P and m at one radius."""
    q = sqrt(1 - r**2)
    bearing = (bend_change - mass / q**2) / (r * q)
    frequency = bend_change / r - 2 * bearing / q
    return bearing, frequency


def report():
    raw = SOURCE.read_bytes()
    targets = []
    for case in json.loads(raw)["cases"]:
        for cap in case["caps"]:
            u, v = cap["u"], cap["v"]
            predicted = cap["weighted_entropy_difference"] / (4 * pi * moments(u, v)[0])
            bearing, frequency = tangent_predictions(v, 3 * predicted, predicted)
            targets.append(
                dict(
                    width=case["width"],
                    rims=[u, v],
                    energy=case["energy"],
                    expected_eta_normalized_volume=predicted,
                    expected_eta_mean_negative_bend=3 * predicted,
                    expected_eta_bearing_at_v=bearing,
                    expected_eta_frequency_at_v=frequency,
                    measured_bearing_at_v=None,
                    measured_frequency_at_v=None,
                    measured_volume=None,
                    measured_mean_negative_bend=None,
                )
            )
    _, z = moments(0.25, 0.375)
    # All J(z) agree for every λ. Only independent shell information picks λ.
    controls = [
        dict(
            shift=lam,
            shell=1 + lam * z,
            mean_negative_bend=3,
            release_at_half=1 - lam / 4,
        )
        for lam in (0, 4, 8)
    ]
    return {
        "scope": "Supplied scalar targets, analytic rivals and prescribed metrics only.",
        "source_sha256": sha256(raw).hexdigest(),
        "targets": targets,
        "optically_degenerate": controls,
        "numerical_band": [0.25, 0.375],
        "controls": [simulate(kind) for kind in rays.CHARTS],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
