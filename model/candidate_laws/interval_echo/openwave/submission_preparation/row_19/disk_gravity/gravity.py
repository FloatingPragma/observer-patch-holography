"""Signed midplane force of a three-dimensional density using two observer geometries."""

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.special import eval_legendre

from .field import interpolate_weights, radial_axis


def quadrature(knots, order):
    x, w = leggauss(order)
    span = np.diff(knots)[:, None] / 2
    return ((knots[:-1, None] + knots[1:, None]) / 2 + span * x).ravel(), (
        span * w
    ).ravel()


class Multipoles:
    def __init__(
        self, field, radii, *, lmax, angular, radial_step, order, radial_ratio
    ):
        self.radii = np.asarray(radii)
        self.shape = field.shape
        radii = self.radii
        limits = radial_axis(
            field.extent, radial_step, radial_ratio, np.r_[radii, field.row["edges"]]
        )
        r, dr = quadrature(limits, order)
        mu, w = quadrature(np.array([0.0, 1.0]), angular)
        ell = np.arange(0, lmax + 1, 2)
        moments = (legvander(mu, lmax)[:, ::2] * eval_legendre(ell, 0)).T
        factors = interpolate_weights(
            field.radius, field.height, r[:, None] * np.sqrt(1 - mu**2), r[:, None] * mu
        )
        size = np.prod(self.shape)
        self.full = np.empty((len(radii), size))
        self.monopole = np.empty_like(self.full)
        for k, R in enumerate(radii):
            inside = r < R
            rel = np.minimum(r / R, R / r)
            powers = rel[:, None] ** ell
            coeff = np.where(inside[:, None], (ell + 1) * rel[:, None], -ell) * powers
            weights = 4 * np.pi * (r * dr)[:, None] * w
            p = (coeff @ moments) * weights
            for dest, vector in (
                (self.full, p),
                (self.monopole, coeff[:, 0, None] * weights),
            ):
                dest[k] = sum(
                    np.bincount(i.ravel(), weights=(vector * q).ravel(), minlength=size)
                    for i, q in factors
                )
        # A unit uniform ball has a known inward force at every enrolled receiver.
        constant = 4 * np.pi * radii**2 / 3
        assert np.allclose(self.full.sum(axis=1), constant, rtol=2e-8, atol=1e-8)

    def apply(self, density):
        return self.full @ density.ravel(), self.monopole @ density.ravel()


def rays(
    field,
    radii,
    densities,
    *,
    directions=28,
    azimuths=24,
    ray_order=3,
    ray_step=0.3,
    ray_ratio=0.055,
):
    """Integrate positive and negative radial columns separately with the receiver at the origin."""
    stack = np.stack([v.ravel() for v in densities], axis=1)
    p, wp = quadrature(np.array([0.0, 1.0]), directions)
    angle, wa = quadrature(np.array([0.0, np.pi / 2]), azimuths)
    p = p[:, None]
    ny = np.sqrt(1 - p * p) * np.cos(angle)
    nz = np.sqrt(1 - p * p) * np.sin(angle)
    weights = (4 * p * wp[:, None] * wa).ravel()
    result = []
    for R in radii:
        # The two rays end exactly at the same galactocentric spherical boundary.
        # A constant radial grid plus one fractional final interval retains the clock geometry.
        knots = radial_axis(
            field.extent + R,
            ray_step,
            ray_ratio,
            np.r_[
                R, R + np.array(field.row["edges"]), R - np.array(field.row["edges"])
            ],
        )
        hemi = []
        for sign in (-1, 1):
            end = np.sqrt(field.extent**2 - R * R * (1 - p * p)) - sign * R * p
            lo = np.minimum(knots[:-1, None, None], end)
            hi = np.minimum(knots[1:, None, None], end)
            x, w = leggauss(ray_order)
            column = np.zeros((weights.size, stack.shape[1]))
            for xi, wi in zip(x, w, strict=True):
                t = (hi + lo + (hi - lo) * xi) / 2
                distance = np.hypot(R + sign * t * p, t * ny)
                z = t * nz
                # Interpolate each axis separately, then sum inclinations with their solid angle.
                factors = interpolate_weights(field.radius, field.height, distance, z)
                dt = (hi - lo) * wi / 2
                for ix, q in factors:
                    column += np.sum(stack[ix] * ((dt * q)[..., None]), axis=0).reshape(
                        weights.size, -1
                    )
            hemi.append(R * (weights @ column))
        result.append(hemi)
    return np.asarray(result)
