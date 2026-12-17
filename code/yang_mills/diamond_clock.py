"""Read two modular clocks from ordered correlations of real probes.

Only the forward and reversed Gram matrices define the clock. The
separate geometric prediction supplies synthetic records for testing
the inverse and is not an argument of modular_spectrum.
"""

import json
from math import atanh, exp, log, pi

import mpmath as mp
import numpy as np
from scipy.optimize import brentq


def entry(i, j):
    """Gram of normalized Gegenbauer windows on the dimension-four line."""
    d = j - i
    if d % 2 == 0:
        factor = mp.mpf(1) / (1 - d * d)
    else:
        factor = 1j * d * mp.pi / 4 if abs(d) == 1 else 0
    return 80 * factor / ((9 + i + j) ** 2 - 1)


def gram(n):
    return mp.matrix([[entry(i, j) for j in range(n)] for i in range(n)])


def modular_spectrum(g):
    """Use the ordered matrix and its reverse. Return frequencies and
    spectral weights of the first real probe. No interval, spacetime
    context, temperature, sample period or Hamiltonian enters.
    """
    # Whiten the symmetric part. The forward and reverse forms then
    # read I+T and I-T, with T Hermitian and purely imaginary.
    l = mp.cholesky((g + g.T) / 2)
    inv = l**-1
    d, v = mp.eighe(inv * ((g - g.T) / 2) * inv.T)
    start = v.H * l.T[:, 0]
    if any(abs(x) >= 1 for x in d):
        raise ArithmeticError("Unresolved positive form")
    freq = np.array([float(2 * mp.atanh(x)) for x in d])
    weight = np.array(
        [float((1 + x) * abs(a) ** 2) for x, a in zip(d, start, strict=True)]
    )
    return freq, weight


def signal(spectrum, s):
    freq, weight = spectrum
    return weight @ np.exp(1j * freq * s)


def elapsed(spectrum, reading):
    """Use the imaginary quadrature in the short monotone interval."""
    return brentq(
        lambda s: signal(spectrum, s).imag - reading.imag, -0.24, 0.24, xtol=1e-14
    )


def held_out(a, b):
    """Three paired writes and the first receiver's fourth write."""
    if len(a) != 4 or len(b) != 3:
        raise ValueError("Use four advances for A and three for B")
    u, v, w, y = (exp(2 * pi * s) for s in a)
    cr = (v - u) * (y - w) / ((w - u) * (y - v))
    p, q, r = (exp(2 * pi * s) for s in b)
    return log(((q - p) * r - cr * (r - p) * q) / ((q - p) - cr * (r - p))) / (2 * pi)


def reference(x, n=128):
    """Independent synthetic overlap of the first pulse and its conformal image.

    Expand (1-x^2)/(1-x*t)^2 in Gegenbauer polynomials with value one
    at t=1. Use the three-term recurrence for multiplication by t.
    """
    if abs(x) > 0.55:
        raise ValueError("Use the central interval")
    j = np.arange(n)
    z = np.zeros(n)
    u = np.zeros(n)
    u[0] = 1
    for i in range(n):
        z += (1 - x * x) * (i + 1) * x**i * u
        w = u / (2 * j + 9)
        u = np.r_[0, w[:-1] * (j[:-1] + 9)] + np.r_[w[1:] * j[1:], 0]
    return np.array([complex(entry(0, i)) for i in range(n)]) @ z


def clipped_signal(matrix, probe, s, band):
    """Hermitian-contraction projection and finite-band modular clock."""
    if band <= 0:
        raise ValueError("Positive frequency band required")
    d, basis = np.linalg.eigh((matrix + matrix.conj().T) / 2)
    d = np.clip(d, -1, 1)
    if not np.isclose(np.linalg.norm(probe), 1):
        raise ValueError("Normalize the real probe in the symmetric metric")
    freq = np.sign(d) * band
    inside = np.abs(d) < 1
    freq[inside] = np.clip(2 * np.arctanh(d[inside]), -band, band)
    return (np.abs(basis.conj().T @ probe) ** 2 * (1 + d)) @ np.exp(1j * s * freq)


def time_error(
    band, tail, s_max, slope, matrix_error, probe_error, marker_error, residual=0.0
):
    """Relative to the exact finite, uncut inversion on the same branch."""
    if (
        slope <= 0
        or band <= 0
        or min(tail, s_max, matrix_error, probe_error, marker_error, residual) < 0
    ):
        raise ValueError(
            "Positive slope, positive band, nonnegative error budgets required"
        )
    return (
        2 * tail
        + (1 + s_max * (1 + exp(band))) * matrix_error
        + 4 * probe_error
        + marker_error
        + residual
    ) / slope


def experiment(n):
    with mp.workdps(55):
        g = gram(n)
        spectrum = modular_spectrum(g)
    freq, weight = spectrum
    sample = np.linspace(-0.24, 0.24, 481)
    derivative = np.cos(np.outer(sample, freq)) @ (weight * freq)
    floor = float(np.min(derivative) - 0.0005 * np.dot(weight, freq**2))
    if floor <= 0:
        raise ArithmeticError("Ambiguous branch of the marker orbit")
    # Two laboratory regions, with different tips. Write raw overlaps.
    times = (-0.25, 0, 0.25, 0.5)
    inputs = [[reference(t / r) for t in times] for r in (1, 2)]
    a, b = [[elapsed(spectrum, y) for y in row] for row in inputs]
    prediction = held_out(a, b[:3])
    affine = b[2] / a[2] * a[3]
    truth = atanh(0.25) / pi
    return {
        "probes": n,
        "smallest_generalized_eigenvalue": float(np.exp(-max(freq))),
        "inverse_branch_derivative_floor": floor,
        "weight_above_frequency_20": float(np.sum(weight[abs(freq) > 20])),
        "readings": [[[float(y.real), float(y.imag)] for y in row] for row in inputs],
        "receiver_1": a,
        "receiver_10": b,
        "held_out": prediction,
        "agreement_error": abs(prediction - b[3]),
        "geometric_error": abs(prediction - truth),
        "constant_rate_error": abs(affine - truth),
        "incorrect_order_imaginary": float(
            signal(modular_spectrum((g + g.T) / 2), prediction).imag
        ),
        "real_part_check": float(
            max(
                abs(signal(spectrum, s).real - y.real)
                for record, row in zip([a, b], inputs, strict=True)
                for s, y in zip(record, row, strict=True)
            )
        ),
    }


def report():
    return {
        "source": "Continuum dimension-four ordered two-point function. Four synthetic comparisons, no finite vacuum samples.",
        "exact_fourth": atanh(0.25) / pi,
        "assumed_error_budget": {
            "band": 20,
            "tail_weight": 4.86e-5,
            "branch_abs": 0.24,
            "slope_lower": 0.232,
            "matrix_error": 1e-13,
            "probe_error": 0,
            "marker_error": 1e-5,
            "residual": 0,
        },
        "example_inversion_error_bound": time_error(
            20, 4.86e-5, 0.24, 0.232, 1e-13, 0, 1e-5
        ),
        "checks": [experiment(n) for n in (4, 8, 16, 32)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
