"""Direct pullback quadrature for tilted station balls."""

import math

import numpy as np
from numpy.polynomial.legendre import leggauss

ROUND_RADIUS = 0.1 / (math.pi / 2 - math.pi / 20)
CUTOFF_PLATEAU = 0.02


def angular_rule(order):
    z, weights = leggauss(order)
    phi = 2 * np.pi * np.arange(2 * order) / (2 * order)
    z, phi = np.broadcast_arrays(z[:, None], phi[None, :])
    z, phi = z.ravel(), phi.ravel()
    s = np.sqrt(1 - z * z)
    n = np.column_stack([z, s * np.cos(phi), s * np.sin(phi)])
    first = np.column_stack([-s, z * np.cos(phi), z * np.sin(phi)])
    second = np.column_stack([np.zeros_like(z), -np.sin(phi), np.cos(phi)])
    return n, np.stack([first, second], axis=1), np.repeat(weights, 2 * order) * np.pi / order


class Slice:
    def __init__(self, gamma, anisotropy, order):
        self.n, self.tangents, self.angular = angular_rule(order)
        self.lift = np.diag([gamma, 1, 1])
        self.dt_squared = np.diag([gamma * gamma - 1, 0, 0])
        self.B = np.diag([2 + anisotropy, 2 - anisotropy, 2])
        self.radial, self.weights = leggauss(order)

    def metric(self, r):
        """Induced three-metric in the orthonormal normal coordinates y=r*n."""
        x = r * self.n @ self.lift
        length = np.linalg.norm(x, axis=1)
        if np.max(length) >= CUTOFF_PLATEAU:
            raise ValueError("quadrature leaves the round, unit-cutoff neighborhood")
        direction = x / length[:, None]
        radial = direction[:, :, None] * direction[:, None, :]
        sinc2 = np.sinc(length / (np.pi * ROUND_RADIUS)) ** 2
        round_metric = radial + sinc2[:, None, None] * (np.eye(3) - radial)
        cross = np.stack([np.cross(x, e) for e in np.eye(3)], axis=2)
        h = round_metric + cross.transpose(0, 2, 1) @ self.B @ cross
        return self.lift @ h @ self.lift - self.dt_squared

    def volume(self, r):
        total = 0
        for u, weight in zip(self.radial, self.weights, strict=True):
            radius = r * (u + 1) / 2
            density = np.sqrt(np.linalg.det(self.metric(radius)))
            total += weight * radius ** 2 * (self.angular @ density)
        return float(r * total / 2)

    def area(self, r):
        surface = self.tangents @ self.metric(r) @ self.tangents.transpose(0, 2, 1)
        return float(r * r * (self.angular @ np.sqrt(np.linalg.det(surface))))
