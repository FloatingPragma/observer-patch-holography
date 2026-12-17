"""Direct signed three-square control on the prepared regular seam.

All three settings use the same temporal windows. Each covariance keeps
the complex phase between every pair of windows before Wick contraction.
"""

import json

import numpy as np

from .colour_sky import weights
from .one_seam import derivative_power
from .sky import channels


def matrices(spacing, window, order, bins, axis, distance=1.5, colours=8, cutoff=32):
    coeff = weights(order, axis)
    width = len(coeff)
    if window <= 0 or spacing <= 0 or colours < 1 or bins < 2 * width * colours:
        raise ValueError("Require separated windows resolved on the frequency grid")
    rings, ring = np.unique(np.repeat(channels(order)[1][:, 3], 2), return_inverse=True)
    step = 2 * np.pi / (bins * window)
    k = (np.arange(int(cutoff / step)) + 0.5) * step
    if len(k) == 0 or k[-1] * spacing > 2:
        raise ValueError("Use a nonempty lower band")
    power = step * derivative_power(k, spacing) * np.exp(-k)
    # Half-bin frequencies. The carrier for window j repeats every bins.
    blocks = (ring == np.arange(len(rings))[:, None]) * coeff
    phase = np.exp(-1j * np.pi * np.arange(width) / bins)
    carriers = np.fft.fft(blocks * phase, n=bins, axis=-1)
    index = np.arange(len(k)) % bins
    home = np.sum(carriers, axis=0)[index]
    away = np.zeros_like(home)
    for z, amp in zip(rings, carriers, strict=True):
        away += amp[index] * np.exp(1j * k * distance * z)
    shifts = width * np.subtract.outer(np.arange(colours), np.arange(colours)).T

    def cross(samples):
        folded = np.pad(samples, (0, (-len(k)) % bins)).reshape(-1, bins).sum(axis=0)
        return np.fft.fft(folded)[shifts % bins] * np.exp(-1j * np.pi * shifts / bins)

    # Insertion 1 at home, 2 and 3 away. Successive Euclidean lags are one.
    return (
        cross(power * home.conj() * away),
        cross(power * abs(away) ** 2),
        cross(power * np.exp(-k) * home.conj() * away),
    )


def readings(c12, c23, c13):
    # Half the centred square, normalized in units of 1/pi^2 per contraction.
    pairs = np.array([np.sum(c * c) / 2 for c in (c12, c23, c13)]) * np.pi**4
    triple = np.sum((c12 @ c23) * c13) * np.pi**6
    normalized = triple / np.prod(np.sqrt(pairs))
    return np.array([*pairs, triple, normalized])


def experiment(spacing, window, order, bins, axis):
    values = matrices(spacing, window, order, bins, axis)
    result = readings(*values)
    reused = readings(*(np.full_like(v, v[0, 0]) for v in values))
    return {
        "spacing": spacing,
        "window": window,
        "order": order,
        "bins": bins,
        "axis": axis,
        "pairs_12_23_13": result[:3].real.tolist(),
        "third": float(result[3].real),
        "normalized": float(result[4].real),
        "largest_imaginary": float(max(abs(result.imag))),
        "reused_normalized": float(reused[4].real),
    }


def report():
    return {
        "domain": "Prepared planar chart, eight families, home at 0 and two remote insertions at 3/2 along axis 3. Euclidean delays one. Components 1 and 3 use indices 0 and 2. Pairs and triple in units pi^-4 and pi^-6. Numerical sums only.",
        "runs": [
            experiment(*settings, axis)
            for settings in [
                (1 / 64, 4, 6, 4096),
                (1 / 128, 8, 10, 8192),
                (1 / 256, 12, 14, 16384),
            ]
            for axis in (0, 2)
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
