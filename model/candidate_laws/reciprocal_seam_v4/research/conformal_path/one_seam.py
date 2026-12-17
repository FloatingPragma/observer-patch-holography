"""Two Maxwell comparisons obtained by filtering one regular seam in time.

The calculation is on the infinite triangular chart with the stated finite
spacings. The individual-pair probability calculation is in receiver.py.
"""

import json

import numpy as np

from .sky import channels

C = np.sqrt(1.5)
V = np.sqrt(3) / 2
H = 1 / 3


def density(m):
    """Density of the triangular Laplacian in its lower band 0 <= m < 8."""
    if np.any(m >= 8) or np.any(m < 0):
        raise ValueError("Use the lower band")
    lower = (5 - m / 2 - np.sqrt(9 - m)) / 2
    upper = lower + np.sqrt(9 - m)
    x, w = np.polynomial.legendre.leggauss(16)
    ans = np.zeros_like(m, dtype=float)
    for t, weight in zip(np.pi * (x + 1) / 4, w, strict=True):
        s = lower + (1 - lower) * np.sin(t) ** 2
        ans += weight / np.sqrt(s * (upper - s))
    return ans / (8 * np.pi)


def derivative_power(k, spacing):
    """Power of a temporally filtered derivative current from a seam difference."""
    m = (2 * np.sin(k * H * C * spacing / 2) / H) ** 2
    raw = C**2 / (3 * V) * m / spacing**2 * density(m)
    return raw * 8 * np.pi * k


def temporal(order, spacing, delay, bins=4096):
    """Direct lag sum including every off-diagonal term, with a finite bandwidth."""
    w, rays = channels(order)
    n = rays[:, 1:]
    first = np.cross(n, [0, 0, 1])
    first /= np.linalg.norm(first, axis=1)[:, None]
    polar = np.stack([first, np.cross(n, first)], axis=1)
    coeff = (np.sqrt(w)[:, None, None] * polar / (4 * np.pi**1.5)).reshape(-1, 3)
    windows = len(coeff)
    if bins < 4 * windows or delay <= 0:
        raise ValueError("Resolve the largest lag")
    offsets = 0.6 * np.repeat(n[:, 2], 2)
    # For each polar ring sum all products of the receiver and reference
    # coefficients at each lag. Both readings use exactly the same seam.
    rings, groups = np.unique(offsets, return_inverse=True)
    lag = np.arange(1 - windows, windows)
    period = 2 * np.pi / delay
    step = period / bins
    cutoff = 24
    k = (np.arange(int(cutoff / step)) + 0.5) * step
    power = step * derivative_power(k, spacing) * np.exp(-k)

    def integrate(x):
        # Fold frequencies separated by 2π/delay before the discrete transform.
        p = power * np.exp(1j * k * x)
        folded = np.pad(p, (0, (-len(p)) % bins)).reshape(-1, bins).sum(axis=0)
        return np.fft.fft(folded)[lag % bins] * np.exp(-1j * np.pi * lag / bins)

    result = np.zeros(3, complex)
    independent = np.zeros(3, complex)
    for idx, x in enumerate(rings):
        kernel = integrate(x)
        for dim in range(3):
            weights = coeff[:, dim]
            products = np.correlate(weights * (groups == idx), weights, mode="full")
            result[dim] += products @ kernel
            independent[dim] += products[windows - 1] * kernel[windows - 1]
    return {
        "spacing": spacing,
        "delay": delay,
        "windows": windows,
        "transverse": result[0].real,
        "longitudinal": result[2].real,
        "cross_window_error": float(max(abs(result - independent))),
        "imaginary_residual": float(max(abs(result.imag))),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            [
                temporal(6, a, d)
                for a, d in [
                    (1 / 16, 1),
                    (1 / 16, 4),
                    (1 / 16, 12),
                    (1 / 32, 12),
                    (1 / 64, 12),
                    (1 / 128, 24),
                ]
            ],
            indent=2,
        )
    )
