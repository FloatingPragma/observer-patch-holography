"""Coincident time windows on prepared v4 guides and a conditional metric test."""

import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ..row_28 import census, guide_current as guide

OUT = Path(__file__).with_suffix(".json")


def vertices():
    phi = (1 + sqrt(5)) / 2
    return np.array(
        [
            np.roll([0, s, phi * t], i)
            for i in range(3)
            for s in (-1, 1)
            for t in (-1, 1)
        ]
    ) / sqrt(1 + phi**2)


def arms(theta):
    u = np.array([cos(theta), sin(theta), 0])
    v = np.array([-sin(theta), cos(theta), 0])
    return (np.outer(u, u) - np.outer(v, v)) / 2


def basis():
    x, y, z = np.eye(3)
    return np.array(
        [
            arms(0) * sqrt(2),
            np.diag([1, 1, -2]) / sqrt(6),
            *[
                (np.outer(a, b) + np.outer(b, a)) / sqrt(2)
                for a, b in ((x, y), (y, z), (z, x))
            ],
        ]
    )


def polarizations(n):
    """Real unit-norm plus and cross tensors perpendicular to n."""
    a = np.cross(n, np.eye(3)[np.argmin(abs(n))])
    a /= np.linalg.norm(a)
    b = np.cross(n, a)
    return np.array(
        [
            (np.outer(a, a) - np.outer(b, b)) / sqrt(2),
            (np.outer(a, b) + np.outer(b, a)) / sqrt(2),
        ]
    )


def overlap(directions, readers):
    # Each of the two copies has its own independent guide per direction.
    z = np.einsum("npij,aij->npa", [polarizations(n) for n in directions], readers)
    return np.einsum("npa,npb->ab", z, z) / len(directions)


def weights(m):
    """First two derivatives of the same smooth window in the m coordinate."""
    u = 4 * (m - 0.5)
    if abs(u) >= 1:
        return 0.0, 0.0
    z = 1 - u * u
    w = np.exp(1 - 1 / z)
    a = -2 * u / z**2
    b = -2 * (1 + 3 * u * u) / z**3
    return 4 * w * a, 16 * w * (a * a + b)


def incoming(resolution, turn=guide.RATE):
    """Compute imaginary ordered comparison from all measured lags."""
    n = resolution
    x, y = np.array([weights(i / n) for i in range(n + 1)]).T
    coeff = guide.ordered(guide.tapes(n, turn)).imag
    sums = np.correlate(x, y, "full")
    # W(-lag) is the conjugate. Divide by i in the commutator.
    k = np.arange(-n, n + 1)
    out = float(sums @ (np.sign(k) * coeff[abs(k)]) / (2 * pi))
    contact = float((sums[n + 1] - sums[n - 1]) * coeff[1] / (2 * pi))
    return dict(
        resolution=n,
        one_step=float(2 * coeff[1]),
        commutator=out,
        one_step_only=contact,
    )


def calibration(cells, entropy_per_cell, raw_gain):
    """Keep the detector gain and the horizon prediction independent."""
    s = cells * entropy_per_cell
    area = 8 * pi**2 / s
    guide_value = pi**2 * raw_gain**2 / cells
    return dict(
        area_kappa=area,
        required_ratio=4 * area / 5,
        required_raw_gain=sqrt(8 / entropy_per_cell),
        chosen_raw_gain=raw_gain,
        guide_kappa=guide_value,
        guide_fraction=guide_value / area,
    )


def report():
    angles = np.array([0, pi / 8, pi / 4, pi / 2])
    readings = [arms(t) for t in angles]
    ico = vertices()
    exact = -quad(lambda m: weights(m)[1] ** 2, 0.25, 0.75, epsabs=1e-9, epsrel=1e-12)[
        0
    ] / (2 * pi)
    return dict(
        scope="Computed ordered signs on v4 preparations. Spatial and tensor assignments supplied.",
        scalar_windows=[incoming(n) for n in (32, 64, 128, 256, 512)],
        continuum=exact,
        frozen=incoming(64, 0),
        arm_degrees=[0, 22.5, 45, 90],
        contractions=overlap(ico, readings)[0].tolist(),
        traceless_eigenvalues=np.linalg.eigvalsh(overlap(ico, basis())).tolist(),
        axis_control=np.linalg.eigvalsh(overlap(np.eye(3), basis())).tolist(),
        nominal_202=calibration(census.CELLS, float(census.PIXEL) / 4, 1.0),
        physical_shear_ratio=None,
        inferred_Newton_constant=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
