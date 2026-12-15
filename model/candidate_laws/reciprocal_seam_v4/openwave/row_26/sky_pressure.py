"""Compare radial pressure and an independent transfer of the flux from two times."""

import json
from math import pi
from pathlib import Path

import numpy as np

from . import sky_volume

OUT = Path(__file__).with_suffix(".json")
GRID = 960
X, W = np.polynomial.legendre.leggauss(12)


def data(profile, m, x):
    """At flat radius x=m*r, return mψ, m²ψ_x, m²ψ_m and radial derivatives."""
    r = x / m
    a, b = m - x, m + x

    def derivative(s):
        return float(profile.curve(s, nu=1)) if profile.lo < s < profile.hi else 0.0

    hp, hm = profile.at(b), profile.at(a)
    dp, dm = derivative(b), derivative(a)
    u = profile.integral(a, b, -1) / (2 * r)
    v = (m * (hp + hm) / 2 - u) / r
    z = m * (hp - hm) / (2 * r)
    n = (m * m * (dp - dm) / 2 - 2 * v) / r
    mix = (m * m * (dp + dm) / 2 - z) / r
    return u, v, z, n, mix


def moments(profile, m, x):
    """J from local gradients and K from independently weighted canonical density."""
    nodes = np.unique(np.r_[0.0, x, np.abs(profile.partition - m)])
    flux = density = 0.0
    for a, b in zip(nodes[:-1], nodes[1:], strict=True):
        for point, weight in zip(X, W, strict=True):
            y = a + (b - a) * (point + 1) / 2
            _, v, z, _, _ = data(profile, m, y)
            factor = (b - a) * weight / 2
            if a >= x:
                flux += factor * v * z / m
            density += factor * y * y * (v * v + z * z) / (2 * m**4 * max(x, y))
    # If the reconstructed pulse integral is not exactly zero, ψ has a static 1/y tail.
    total = profile.integral(profile.lo, profile.hi, -1)
    density += total**2 / (16 * nodes[-1] ** 2)
    return float(flux), float(density)


def comparison(profile, m, r):
    x = m * r
    h = 1 - r * r
    u, v, z, n, mix = data(profile, m, x)
    rho = z * z / 2 + v * v / 6 - u * (n + 2 * v / r) / 3
    j = (2 * v * z - u * mix) / 3
    p = v * v / 2 + z * z / 6 - u * n / 3
    stress = (r * r * rho + 2 * r * j + p) / h
    mass = pi * profile.integral(m - x, m + x, 1) - 2 * pi * r * (
        u * u + 2 * r * u * (v + r * z) / 3
    )
    target = mass + 4 * pi * r**3 * stress
    local = (v * v + z * z) / 2 + u * v / r
    derivative = v * n + z * mix + (v * v + u * n) / r - u * v / r**2
    raw = target - 4 * pi * r * r * h * (derivative - v * z)
    partial = raw + 4 * pi * r * r * h * derivative
    flux, _ = moments(profile, m, x)
    step = 1e-6
    by_density = (
        m**3
        * (moments(profile, m + step, x)[1] - moments(profile, m - step, x)[1])
        / (2 * step)
    )
    return dict(
        m=m,
        r=r,
        mass=mass,
        pressure=stress,
        release_target=target,
        volume_only=raw,
        local_only=partial,
        flux=flux,
        flux_from_density=by_density,
        correction=-4 * pi * (local + flux),
    )


def report():
    return dict(
        scope="Calculated pressure and conditional metric responses. No geometric observations.",
        sweeps_per_unit=GRID,
        density_half_step=1e-6,
        cases=[
            dict(
                width=width,
                points=[comparison(profile, m, 1 / 128) for m in (0.496, 0.5, 0.504)],
            )
            for width in (1 / 80, 1 / 160)
            for profile in (sky_volume.Profile(GRID, width),)
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
