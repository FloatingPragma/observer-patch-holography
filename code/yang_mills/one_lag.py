"""Finite tests of the single-separation criterion. No Yang-Mills Hamiltonian assumed."""

import json
from fractions import Fraction
from math import atan, pi

import numpy as np


def maxwell_ratio(resolution, lag):
    """Cancel the common field normalization. Inputs are positive integers."""
    if resolution <= 0 or lag <= 0:
        raise ValueError("Positive resolution and lag required")
    return Fraction(2 * resolution, 2 * resolution + lag) ** 4


def real_time_lag(amplitudes, times, radius, lag, norm_product, speed, error):
    """Integrate bins of written real-time readings with the exact Cauchy masses.

    The caller bounds the amplitude by norm_product, its time derivative by
    speed and the absolute measurement error including calibration by error.
    Bins are Voronoi intervals inside [-radius, radius]. The error returned
    is analytical and excludes floating-point rounding.
    """
    t = np.asarray(times, float)
    a = np.asarray(amplitudes, complex)
    if (
        t.ndim != 1
        or len(t) == 0
        or t.shape != a.shape
        or not np.all(np.isfinite(t))
        or not np.all(np.isfinite(a))
        or not np.all(np.isfinite([radius, lag, norm_product, speed, error]))
        or not np.all(np.diff(t) > 0)
        or np.max(abs(t)) > radius
        or min(radius, lag) <= 0
        or min(norm_product, speed, error) < 0
    ):
        raise ValueError("Check the ordered readings, time interval and calibration")
    edges = np.r_[-radius, 0.5 * (t[1:] + t[:-1]), radius]
    masses = np.diff(np.arctan(edges / lag)) / pi
    displacement = np.maximum(t - edges[:-1], edges[1:] - t)
    tail = norm_product * 2 * atan(lag / radius) / pi
    return masses @ a, tail + masses @ (speed * displacement + error)


def ceiling(gram, transfer, q, eps_g=0, eps_t=0):
    """Upper error estimate for the largest eigenvalue of T - qG on a finite list."""
    g = np.asarray(gram, complex)
    t = np.asarray(transfer, complex)
    if (
        not 0 < q < 1
        or not np.isfinite([eps_g, eps_t]).all()
        or min(eps_g, eps_t) < 0
        or g.ndim != 2
        or len(g) == 0
        or g.shape != t.shape
        or not np.array_equal(t, t.conj().T)
        or not np.array_equal(g, g.conj().T)
        or not np.isfinite(g).all()
        or not np.isfinite(t).all()
    ):
        raise ValueError("Expected two Hermitian matrices and a valid comparison")
    return np.linalg.eigvalsh(t - q * g)[-1] + len(g) * (eps_t + q * eps_g)


def electric(resolution, lag, radius, samples):
    """Input the normalized Maxwell autocorrelation at real, calibrated times."""
    t = np.linspace(-radius, radius, samples)
    a = (2 * resolution / (2 * resolution + 1j * t)) ** 4
    value, bound = real_time_lag(a, t, radius, lag, 1, 2 / resolution, 0)
    return {
        "resolution": resolution,
        "lag": lag,
        "radius": radius,
        "samples": samples,
        "ratio": str(maxwell_ratio(resolution, lag)),
        "estimate": float(value.real),
        "bound": float(bound),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "maxwell": [electric(r, 1, 128, 65537) for r in (1, 4, 16, 64)],
                "mixed_excess": float(
                    ceiling(np.eye(2), np.array([[3, 2], [2, 3]]) / 8, 0.5)
                ),
            },
            indent=2,
        )
    )
