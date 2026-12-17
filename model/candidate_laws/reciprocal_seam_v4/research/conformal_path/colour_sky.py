"""Compare a single regular seam with the colour-singlet Maxwell limit.

Compute every inter-window covariance. Equal-channel duplication is a
control: it can pass the normalized two-point comparison, yet gives
the wrong third measurement. The computation assumes the inherited
planar Gaussian field and the indicated temporal filters.
"""

import json

import numpy as np

from .one_seam import derivative_power
from .sky import channels


def weights(order, axis):
    """Coefficient of B_axis = (n cross e)_axis on each sky channel."""
    w, rays = channels(order)
    n = rays[:, 1:]
    e = np.cross(n, [0, 0, 1])
    e /= np.linalg.norm(e, axis=1)[:, None]
    polar = np.stack((e, np.cross(n, e)), axis=1)
    return (
        np.sqrt(w)[:, None]
        * np.cross(n[:, None, :], polar)[:, :, axis]
        / (4 * np.pi**1.5)
    ).ravel()


def contractions(c0, c1, c2):
    """Wick contractions at times 0, 1 and 2, with per-insertion centering.

    For each ordered edge use its own orientation of the covariance.
    At finite spacing the matrices need not be real or diagonal.
    """
    var = 2 * np.sum(c0 * c0)
    pair = 2 * np.sum(c1 * c1) / var
    three = 8 * np.sum((c1 @ c1) * c2) / (var**1.5)
    if var.real <= 0 or max(abs(x.imag) for x in [var, pair, three]) > 1e-10:
        raise ArithmeticError("Ordered comparison has no positive normalization")
    return float(pair.real), float(three.real)


def experiment(spacing, delay, order=6, axis=0, bins=4096):
    coeff = weights(order, axis)
    active = len(coeff)
    count = 8 * active
    if delay <= 0 or bins < 2 * count or spacing <= 0:
        raise ValueError("Resolve all distinct windows")
    delta = 2 * np.pi / (bins * delay)
    k = (np.arange(int(28 / delta)) + 0.5) * delta
    power = delta * derivative_power(k, spacing) * np.exp(-k)
    lag = np.arange(1 - count, count)
    products = np.correlate(coeff, coeff, mode="full")
    shifts = np.arange(-7, 8)[:, None] * active + np.arange(1 - active, active)
    offsets = np.subtract.outer(np.arange(8), np.arange(8)) + 7

    def covariance(tau):
        v = power * np.exp(-tau * k)
        folded = np.pad(v, (0, (-len(v)) % bins)).reshape(-1, bins).sum(axis=0)
        kernel = np.fft.fft(folded)[lag % bins] * np.exp(-1j * np.pi * lag / bins)
        block = kernel[count - 1 + shifts] @ products
        return block[offsets]

    c = [covariance(tau) for tau in (0, 1, 2)]
    pair, triple = contractions(*c)
    reused = contractions(*(np.full_like(m, m[0, 0]) for m in c))
    return {
        "spacing": spacing,
        "window_separation": delay,
        "windows": count,
        "magnetic_axis": axis,
        "variance_per_channel": float(c[0][0, 0].real),
        "off_diagonal_max": float(
            max(np.max(np.abs(m - np.diag(np.diag(m)))) for m in c)
        ),
        "pair": pair,
        "triple": triple,
        "same_windows_pair": reused[0],
        "same_windows_triple": reused[1],
    }


def cubic(n, order=80):
    """A distinct calculation on the quadratic spatial curl lattice.

    Integrate a symmetric component over the positive momentum octant.
    Cubic symmetry reduces the transverse diagonal to 2/3 under this
    radial integral. Keep the actual lattice frequency, not |p|.
    """
    x, w = np.polynomial.legendre.leggauss(order)
    q = np.pi * (x + 1) / 2
    m = 4 * np.sin(q / 2) ** 2
    p = n * np.sqrt(m[:, None, None] + m[None, :, None] + m)
    weights = w[:, None, None] * w[None, :, None] * w / 8
    mass = weights * p * np.exp(-p)
    c = [float(np.sum(mass * np.exp(-tau * p))) * n**3 / 3 for tau in (0, 1, 2)]
    pair, triple = contractions(*(np.eye(8, dtype=complex) * v for v in c))
    return {
        "width_in_links": n,
        "variance_per_channel": c[0],
        "pair": pair,
        "triple": triple,
    }


def report():
    return {
        "domain": "Numerical quadratures of the regular-seam and quadratic colour limits at r=1/2. No finite interacting cube data.",
        "seam": [
            experiment(a, b)
            for a, b in [
                (1 / 16, 1),
                (1 / 16, 4),
                (1 / 32, 8),
                (1 / 64, 12),
                (1 / 128, 16),
            ]
        ],
        "quadratic_curl": [cubic(n) for n in (2, 4, 8, 16, 32)],
        "continuum": {
            "variance_per_channel": 1 / np.pi**2,
            "pair": 1 / 256,
            "triple": 1 / 20736,
            "same_windows_triple": np.sqrt(8) / 20736,
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
