"""Predict transition bands from the measured chamber coefficients."""

import numpy as np
from scipy.linalg import eigh_tridiagonal


def unit_potential(j):
    # Dimensionless finite mid-shell potential for one source, wall at bin 4096.
    drop = np.empty(len(j))
    offsets = (np.arange(1024) + 0.5) / 1024
    for i in range(0, len(j), 128):
        drop[i : i + 128] = (1 / (j[i : i + 128, None] + offsets) ** 2).mean(axis=1)
    return np.cumsum(drop[::-1])[::-1]


def predict(reading):
    kinetic = reading["stencilKinetic"]
    attraction = reading["stencilAttraction"]
    j = np.arange(1, 4096, dtype=float)
    v = unit_potential(j)
    # Scale H by its measured kinetic coefficient. In each subinterval
    # eigenvalues are nonincreasing with attraction by the min-max principle.
    ratios = np.linspace(attraction[0] / kinetic[1], attraction[1] / kinetic[0], 17)
    spectra = []
    for ratio in ratios:
        ends = []
        for ell in (0, 1, 2):
            d = 1 + ell * (ell + 1) / (2 * j * j) - ratio * v
            ends.append(
                eigh_tridiagonal(
                    d,
                    np.full(len(d) - 1, -0.5),
                    select="i",
                    select_range=(0, 5),
                    eigvals_only=True,
                    lapack_driver="stebz",
                )
            )
        spectra.append(ends)
    band = {n: [float("inf"), 0] for n in (3, 4, 5, 6)}
    for low, high in zip(spectra, spectra[1:]):
        for n, interval in band.items():
            for ell in (0, 2):
                root = n - ell - 1
                lo = high[ell][root] - low[1][0]
                hi = low[ell][root] - high[1][0]
                assert lo > 0
                interval[0] = min(interval[0], 0.75 * kinetic[0] * lo)
                interval[1] = max(interval[1], 0.75 * kinetic[1] * hi)
    # One full Fourier bin allowance plus an outward numerical eigensolver margin.
    pad = 1 / 131072 + 1e-9
    return {n: [lo - pad, hi + pad] for n, (lo, hi) in band.items()}
