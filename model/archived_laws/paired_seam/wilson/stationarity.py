"""Can density repair sustain the parity-paired trial sea?

All quantities are finite bounds on readings after releasing the preparation.
No spectral fit or many-body factorization is used for the evolution.
"""

from dataclasses import dataclass
from math import hypot, isfinite, pi, sqrt

import numpy as np


@dataclass(frozen=True)
class Bounds:
    slope: float
    curvature: float
    clock_target: float
    gain: float
    energy_drop_per_home: float


def wilson_parts(d):
    """Check spin conjugation and certify the positive Wilson part by scaling."""
    size = d.shape[0]
    if not size or size % 2 or d.shape != (size, size) or not np.isfinite(d.data).all():
        raise ValueError("Expected a finite spin transport matrix")
    flip = np.arange(size) ^ 1
    if (d - d.getH()).nnz or (d + d[flip][:, flip].conjugate()).nnz:
        raise ValueError("Expected Hermitian transport with spin conjugation")
    spin = (-1.)**np.arange(size)
    w = ((d.multiply(spin[:, None]) + d.multiply(spin[None, :])) / 2).tocsr()
    return w


def bounds(d, area, mass, mu_max=1.0):
    """Supply positive cell areas, the *preparation* parameter and a load bound.

    For the v6 matrix, scaling both spin rows by sqrt(area) gives the
    semidefinite magnetic Laplacian. The tolerance only covers input rounding.
    """
    if not (isfinite(mass) and isfinite(mu_max) and mu_max >= 0):
        raise ValueError("Invalid trial mass or interaction bound")
    w = wilson_parts(d)
    n = d.shape[0] // 2
    if np.shape(area) != (n,) or not np.all(np.isfinite(area)) or np.min(area) <= 0:
        raise ValueError("Invalid Wilson areas")
    scale = np.repeat(np.sqrt(area), 2)
    if np.min((2 * w.diagonal().real * scale - abs(w) @ scale) / scale) < -1e-10:
        raise ValueError("Wilson positivity check failed")
    trace = float(w.diagonal().real.sum())
    row = float(np.max(abs(d).sum(axis=1)))
    curvature = 16 * row**2 + 48 * mu_max * row
    if mass == 0 or trace == 0:
        return Bounds(0., curvature, 0., 0., 0.)
    # Jensen's inequality twice, with uniform and Wilson spectral weights.
    second = float(np.vdot(d.data, d.data).real / (2 * n))
    weighted = float((d.conjugate().multiply(w @ d)).sum().real / trace)
    ratio = abs(mass) / sqrt(mass**2 + weighted)
    slope = mass**2 * trace / (n * sqrt(mass**2 + second) * sqrt(mass**2 + weighted))
    # A uniform rotation can lower the trial energy even without a clock.
    drop = trace / n * ratio**2 / (hypot(1, ratio) + 1)
    target = slope / curvature
    if 1.1 * target >= 1 / (2 * sqrt(17)):
        raise ValueError("Clock target outside the first rising arc")
    gain = certified_change(slope, curvature, 0.9 * target, 1.1 * target)
    return Bounds(slope, curvature, target, gain, drop)


def certified_change(slope, curvature, low, high):
    """Bounds from the excess over one half at the negative Y clock port."""
    if not (0 <= low <= high <= 1 / (2 * sqrt(17)) and slope >= 0 and curvature >= 0):
        raise ValueError("Invalid clock interval or drift bounds")
    return min(slope * s - curvature * s**2 / 2 for s in (low, pi * high / 2))
