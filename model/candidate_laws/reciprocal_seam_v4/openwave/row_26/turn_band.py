"""Test the angular integral and conformal controls. All tracks are synthetic."""

import json
from math import sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import turn_slope as turn

OUT = Path(__file__).with_suffix(".json")
U, V = 0.25, 0.5
PROFILES = (
    "inverse",
    "spatial_only",
    "lapse_only",
    "shaped",
    "conformal",
    "conformal_plus",
)
NODES, WEIGHTS = leggauss(80)


def weights(u, v):
    def start(r):
        return -np.sqrt(1 - 2 * r * r) / r + 2 * r / np.sqrt(1 - 2 * r * r)

    if not 0 < u < v < 1 / sqrt(2):
        raise ValueError("need a band below the critical radius")
    return start(v) - start(u)


def pulse(r, profile, u, v):
    """Family at FIXED areal radius. Input m, n and n' are controls only."""
    q = 1 - r * r
    a = 1 / (u * (1 - u * u)) - 1 / (r * q)
    da = (1 - 3 * r * r) / (r * q) ** 2
    if profile == "inverse":
        return 1 + 0 * r, a, da
    if profile == "spatial_only":
        n = -r / q - np.arctanh(r)
        return 1 + 0 * r, n, -2 / q**2
    if profile == "lapse_only":
        n = -1 / r + np.arctanh(r)
        return 0 * r, n, 1 / (r * r * q)
    if profile == "shaped":
        return (
            1 + 0.3 * np.cos(43 * r),
            np.sin(13 * r) + 0.4 * r,
            13 * np.cos(13 * r) + 0.4,
        )
    if profile in ("conformal", "conformal_plus"):
        # Exact endpoint-preserving conformal direction in the areal chart.
        t = (r - u) / (v - u)
        du, dv = [1 / (x * x * (1 - 2 * x * x)) for x in (u, v)]
        psi = (v - u) * t * (1 - t) * (du * (1 - t) - dv * t)
        grad = (1 - 2 * t) * (du * (1 - t) - dv * t) - t * (1 - t) * (du + dv)
        power = int(profile == "conformal_plus")
        return (
            power - r**3 * psi - r * r * q * grad,
            power * a + psi / q,
            power * da + grad / q + 2 * r * psi / q**2,
        )
    raise ValueError("unknown control")


def read(track, b):
    """The estimator sees only one matched track and the two rim labels."""
    angle, landing, azimuth_weights = track
    radius = b / np.sin(angle)
    if max(radius) >= 1:
        raise ValueError("optical pole")
    w = 2 * radius / (1 - radius**2) ** 1.5
    moment = azimuth_weights @ (w * radius / np.tan(angle))
    return float(moment), float(np.log(b / np.sin(landing)))


def simulate(drive, profile, u=U, v=V, launch=0.5):
    r = (u + v) / 2 + (v - u) / 2 * NODES
    b = u * launch / np.sqrt(1 - u * u)

    def factors(x):
        m, n, _ = pulse(x, profile, u, v)
        lapse = np.sqrt(1 - x * x) * np.exp(drive * (n - pulse(u, profile, u, v)[1]))
        return np.sqrt(1 - x * x - 2 * drive * m / x), x / lapse

    f, y = factors(r)
    theta = np.arcsin(b / y)
    dphi = (v - u) / 2 * WEIGHTS * np.tan(theta) / (r * f)
    terminal = np.arcsin(b / factors(v)[1])
    return read((theta, terminal, dphi), b)


def estimate(profile, u=U, v=V, launch=0.5):
    def diff(h):
        y, z = (np.array(simulate(e, profile, u, v, launch)) for e in (h, -h))
        return (y - z) / (2 * h)

    j, log = (4 * diff(1e-5) - diff(2e-5)) / 3
    adjustment = (1 - v * v) / (1 - 2 * v * v) ** 1.5 * log
    return dict(
        moment=float(j),
        rim_term=float(adjustment),
        inferred=float((j - adjustment) / weights(u, v)),
    )


def direct(r, profile, u=U, v=V):
    m, _, gradient = pulse(r, profile, u, v)
    q = 1 - r * r
    return r * r * (q * gradient + 2 * m / q)


def intervals():
    """Read 65 reported pairs, including errors. Fixed inner launch and radius."""
    obs = json.loads((OUT.parents[1] / "row_27" / "optical_rings.json").read_bytes())
    es, ea = obs["sine_error"], obs["azimuth_error"]
    out = []
    for band in obs["bands"]:
        u, v = band["radii"]
        b = u * obs["launch"] / np.sqrt(1 - u * u)

        def cost(s):
            R = b / s
            assert b < s < 1 and R < 1
            return (2 * R**2 / (1 - R**2) ** 1.5) * np.sqrt(1 - s * s) / s

        rows = []
        for example in band["controls"]:
            screen = example["screen"]
            lo = hi = 0
            for (s, a), (z, d) in zip(screen[:-1], screen[1:], strict=True):
                assert 0 < z + es < s - es and d - a > 2 * ea
                lo += (d - a - 2 * ea) * cost(s + es)
                hi += (d - a + 2 * ea) * cost(z - es)
            assert 0 < lo < hi
            rows.append([float(lo - 1e-12), float(hi + 1e-12)])
        out.append(dict(radii=[u, v], moment_bounds=rows, weight=weights(u, v)))
    return out


def report():
    targets = json.loads(turn.OUT.read_bytes())
    return dict(
        scope="Supplied spherical geometry controls. No observed track or absolute area calibration.",
        samples=intervals(),
        radii=[U, V],
        launch_sine=0.5,
        weight=weights(U, V),
        expected_eta_times_integral=[
            p["entropy_pair_E"] * weights(U, V) / 4 for p in targets["pulses"]
        ],
        synthetic={
            k: dict(**estimate(k), ends=[float(direct(x, k)) for x in (U, V)])
            for k in PROFILES
        },
        measured_path=None,
        measured_eta=None,
        measured_slope=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
