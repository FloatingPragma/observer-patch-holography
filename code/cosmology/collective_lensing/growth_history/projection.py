"""Full spherical projection of the specified compact-covariance pool field."""

import math

import numpy as np


def bump(t, half_width=0.5):
    t = np.asarray(t)
    return np.where(
        abs(t) < half_width,
        4 / (3 * half_width) * np.cos(np.pi * t / (2 * half_width)) ** 4,
        0.0,
    )


def intensity(x, centers, coefficients, half_width=0.5):
    x = np.asarray(x)
    safe = np.maximum(x, np.finfo(float).tiny)
    values = sum(
        a * bump(np.log(safe / (1 / theta)), half_width) / safe
        for theta, a in zip(centers, coefficients, strict=True)
    )
    return np.where(x > 0, values, 0.0)


def overlap_table(order=128, points=4097):
    node, weight = np.polynomial.legendre.leggauss(order)
    mu = (node + 1) / 2
    phi = (node + 1) * np.pi / 4
    directions = np.stack(
        np.broadcast_arrays(
            np.sqrt(1 - mu[:, None] ** 2) * np.cos(phi),
            np.sqrt(1 - mu[:, None] ** 2) * np.sin(phi),
            mu[:, None],
        ),
        axis=-1,
    ).reshape(-1, 3)
    weights = np.outer(weight / 2, weight / 2).ravel()
    radius = np.linspace(0, math.sqrt(3), points)
    overlap = np.zeros(points)
    small = radius <= 1
    r = radius[small]
    overlap[small] = 1 - 1.5 * r + 2 / np.pi * r * r - r**3 / (4 * np.pi)
    indices = np.flatnonzero(~small)
    for start in range(0, len(indices), 32):
        idx = indices[start : start + 32]
        overlap[idx] = (
            np.prod(
                np.maximum(0, 1 - radius[idx, None, None] * directions[None, :, :]),
                axis=2,
            )
            @ weights
        )
    return radius, overlap


def full_sphere(
    ellmax,
    centers,
    coefficients,
    *,
    radial=64,
    separation=64,
    angular=512,
    orientation=128,
    overlap_points=4097,
):
    """Project the unequal-time covariance, without a Limber or thin-shell step."""
    centers = np.asarray(centers)
    coefficients = np.asarray(coefficients)
    edges = np.unique(np.r_[np.exp(-0.5) / centers, 1 / centers, np.exp(0.5) / centers])
    node, weight = np.polynomial.legendre.leggauss(radial)
    xx = []
    ww = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        xx.extend((a + b) / 2 + (b - a) * node / 2)
        ww.extend(weight * (b - a) / 2)
    x = np.array(xx)
    wx = np.array(ww)
    dn, dw = np.polynomial.legendre.leggauss(separation)
    d = dn * math.sqrt(3)
    dw *= math.sqrt(3)
    xp = x[:, None] + d[None, :]
    f = intensity(x, centers, coefficients)
    fp = intensity(xp, centers, coefficients)
    xxp = x[:, None] * xp
    base = xxp * np.sqrt(f[:, None] * fp) * wx[:, None] * dw[None, :]
    gn, gw = np.polynomial.legendre.leggauss(angular)
    xmin = float(edges[0])
    gmax = 2 * math.asin(math.sqrt(3) / (2 * xmin))
    angle = (gn + 1) * gmax / 2
    gw *= gmax / 2
    table = overlap_table(orientation, overlap_points)
    xi = []
    for g in angle:
        distance = np.sqrt(
            np.maximum(0, d[None, :] ** 2 + 4 * xxp * math.sin(g / 2) ** 2)
        )
        xi.append(float(np.sum(base * np.interp(distance, *table, right=0))))
    weight = np.array(xi) * np.sin(angle) * gw * 2 * np.pi
    mu = np.cos(angle)
    spectra = np.empty(ellmax + 1)
    previous = np.ones_like(mu)
    current = mu.copy()
    spectra[0] = weight @ previous
    if ellmax >= 1:
        spectra[1] = weight @ current
    for ell in range(2, ellmax + 1):
        following = ((2 * ell - 1) * mu * current - (ell - 1) * previous) / ell
        spectra[ell] = weight @ following
        previous, current = current, following
    return spectra, dict(
        radial=radial,
        separation=separation,
        angular=angular,
        orientation=orientation,
        overlap_points=overlap_points,
        maximum_correlation_angle_rad=gmax,
        minimum_spectrum=float(spectra.min()),
    )
