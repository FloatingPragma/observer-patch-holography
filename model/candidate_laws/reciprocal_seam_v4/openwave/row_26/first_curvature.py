"""One-direction modular bound on the prepared sky. No metric is evolved."""

import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn

from . import sky_pair as pair


def rays(axis, k0, q):
    """Normalized k² weights on a band and uniform directions on the packet cap."""
    x, w = leggauss(q)
    u = (7 + x) / 8
    theta = np.arange(2 * q) * np.pi / q
    nx = np.sqrt(1 - u[:, None] ** 2) * np.cos(theta)
    ny = np.sqrt(1 - u[:, None] ** 2) * np.sin(theta)
    nz = u[:, None] * np.ones_like(nx)
    n = np.stack((nx, ny, nz), axis=-1).reshape((-1, 3))
    if axis == 0:
        n = n[:, [2, 1, 0]]
    if axis == -1:
        n[:, -1] *= -1
    d = np.eye(3)[axis if axis >= 0 else 2] * (-1 if axis < 0 else 1)
    e = np.eye(3)[1] - (n + d) * (n[:, 1] / (1 + n @ d))[:, None]
    b = np.cross(n, e)
    k = k0 + (x + 1) / 2
    weights = np.outer(w * k**2 / (w @ k**2), np.repeat(w / (4 * q), 2 * q)).ravel()
    f = np.tile(np.c_[e, b], (q, 1))
    return (k[:, None, None] * n).reshape((-1, 3)), weights[:, None] * f


def integ(axis, q, R=0.125):
    """Modular integral in units of the constant crossed central source."""
    a, u = rays(2, 1, q)
    b, v = rays(axis, 2, q)
    x = R * np.sqrt(
        np.sum(a * a, 1)[:, None] + np.sum(b * b, 1)[None, :] + 2 * (a @ b.T)
    )
    # The normalized radial integral tends to one at exactly zero wave vector.
    kernel = np.ones_like(x)
    mask = x > 1e-7
    kernel[mask] = 15 * spherical_jn(2, x[mask]) / x[mask] ** 2
    kernel[~mask] -= x[~mask] ** 2 / 14
    return np.sum((u @ v.T) * kernel) / (15 / 16) ** 2


OUT = Path(__file__).with_suffix(".json")


def moment(ell):
    return 4 * pi * ell**4 / 15


def budget(ell, dtau, signal):
    # Angular average of the squared spatial phase over a radial modular kernel.
    b = 25 * ell**2 / (7 * (15 / 16) ** 2)
    assert 0 <= b < 1 and signal > dtau >= 0
    return 2 * pi * moment(ell) * (1 - b) * (signal - dtau)


def receipt():
    data = json.loads(pair.OUT.read_text())
    t = data["dial_order"][1]
    point = 3325 / (2048 * pi**2 * sqrt(15))
    arms = {}
    for ell in [1 / 8, 1 / 4]:
        w = next(x for x in data["reports"] if x["half_width"] == ell / 2)
        lo, hi = w["E_y"]
        # Detector probabilities and the phase dial are distinct calibrations.
        gain = 4 * pi * w["half_width"] ** 2 / 5
        assert abs(gain - w["lambda"]) < 6e-13
        factor = exp(1) * (1 + t * t) / (t * gain**2)
        obs = (lo - hi) * factor
        sys = 13 * w["half_width"] ** 2 / 14
        assert obs <= point + 1e-10 and point - obs <= sys * point + 1e-10
        # Finite resolution is a design choice. Include rounding on both means.
        tol = 1e-9
        floor = budget(ell, 2 * tol * factor, obs)
        ratios = [integ(axis, 5, ell) for axis in (0, 2, -1)]
        arms[str(ell)] = dict(
            observed_window_slope=round(obs, 10),
            probability_allowance=tol,
            point_slope_lower=round(obs - 2 * tol * factor, 10),
            ideal_relative_bound=round(25 * ell**2 / (7 * (15 / 16) ** 2), 10),
            modular_floor=round(floor, 14),
            quadrature=[round(float(x), 10) + 0.0 for x in ratios],
            ideal_crossed_estimate=round(2 * pi * moment(ell) * point * ratios[0], 14),
        )
    return dict(
        domain="flat vacuum Maxwell ball comparison, c = hbar = 1",
        quadrature_order=["crossed", "parallel", "opposite"],
        point=round(point, 12),
        arms=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
