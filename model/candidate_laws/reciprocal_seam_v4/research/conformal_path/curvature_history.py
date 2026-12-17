"""Predict a withheld square comparison from temporal windows on one regular seam.

Finite quadrature on a prepared planar chart. All windows use the same
current spectrum. The predicted and direct amplitudes keep cross terms
between windows and between colour families, including imaginary parts.
"""

import json
from math import comb, factorial

import numpy as np
from scipy.signal import convolve2d

from .colour_sky import weights
from .one_seam import derivative_power
from .sky import channels


def setup(spacing, delay, order, bins, cutoff, colours):
    coeff = weights(order, 2)
    windows = colours * len(coeff)
    if delay <= 0 or spacing <= 0 or bins < 2 * windows or colours < 1:
        raise ValueError("Resolve every window on the positive-frequency band")
    direction = np.repeat(channels(order)[1][:, 3], 2)
    step = 2 * np.pi / (bins * delay)
    k = (np.arange(int(cutoff / step)) + 0.5) * step
    if not len(k) or k[-1] * spacing > 2:
        raise ValueError("Use a nonempty lower band")
    return coeff, direction, k, step * derivative_power(k, spacing) * np.exp(-k)


def windows(spacing, delay, order, bins, cutoff, colours, degree, offset):
    """Return the Taylor Gram table with factorials divided out, plus a direct check."""
    coeff, direction, k, power = setup(spacing, delay, order, bins, cutoff, colours)
    width = len(coeff)
    rings = np.unique(direction)
    blocks = coeff * (direction == rings[:, None])
    products = np.array(
        [[np.correlate(right, left, "full") for right in blocks] for left in blocks]
    )
    lag = np.arange(1 - colours, colours)
    shifts = width * lag[:, None] + np.arange(1 - width, width)

    def kernel(v):
        folded = np.pad(v, (0, (-len(v)) % bins)).reshape(-1, bins).sum(axis=0)
        return np.fft.fft(folded)[shifts % bins] * np.exp(-1j * np.pi * shifts / bins)

    # G_ij = <A^(i)(0), A^(j)(0)> / (i! j!) for one pair of colours.
    powers = np.array([rings**i / factorial(i) for i in range(degree)])
    table = np.zeros((len(lag), degree, degree), complex)
    moments = []
    moment = power.copy()
    for n in range(2 * degree + 1):
        moments.append(float(np.sum(moment)))
        if n < 2 * degree - 1:
            ring_gram = (
                products.reshape(len(rings) ** 2, -1) @ kernel(moment).T
            ).reshape(len(rings), len(rings), len(lag))
            for i in range(max(0, n - degree + 1), min(n + 1, degree)):
                j = n - i
                table[:, i, j] = (
                    (-1j) ** i
                    * 1j**j
                    * np.einsum("a,b,abl->l", powers[i], powers[j], ring_gram)
                )
        moment = moment * k
    # Withheld setting. Both arguments enter the phase with the same sign.
    direct = np.zeros(len(lag), complex)
    sums = rings[:, None] + rings
    for x in np.unique(sums):
        direct += kernel(power * np.exp(1j * offset * x * k)) @ products[sums == x].sum(
            axis=0
        )
    # Two directed contractions, with no absolute squares in either word.
    gram = np.zeros((degree, degree), complex)
    for block, count in zip(table, colours - abs(lag), strict=True):
        gram += 2 * count * convolve2d(block, block)[:degree, :degree]
    norm2 = gram[0, 0].real
    if norm2 <= 0 or abs(gram[0, 0].imag) > 1e-11:
        raise ArithmeticError("Nonpositive normalization")
    held = 2 * np.sum((colours - abs(lag)) * direct**2) / norm2
    # Uniform bound on a translated derivative of the two-particle vector.
    # Do not assume finite windows give exact spatial translation invariance.
    moment2 = sum(
        comb(2 * degree, j)
        * moments[j]
        * moments[2 * degree - j]
        * np.outer(abs(rings) ** j, abs(rings) ** (2 * degree - j))
        for j in range(2 * degree + 1)
    )
    amplitudes = np.abs(blocks).sum(axis=1)
    limit = (
        colours
        * np.sqrt(2 / norm2)
        * (amplitudes @ np.sqrt(moment2) @ amplitudes)
        * abs(offset) ** degree
        / factorial(degree)
    )
    return gram / norm2, held, float(limit)


def predict(gram, offset):
    """Read only the normalized home derivatives."""
    scale = offset ** np.arange(len(gram))
    return (scale * (-1) ** np.arange(len(scale))) @ gram @ scale


def experiment(
    spacing=1 / 128,
    delay=16,
    order=6,
    bins=4096,
    cutoff=40,
    colours=8,
    degree=32,
    offset=0.25,
):
    if type(degree) is not int or not 1 <= degree <= 40:
        raise ValueError("Derivative count must be between one and forty")
    gram, held, r = windows(
        spacing, delay, order, bins, cutoff, colours, degree, offset
    )
    prediction = predict(gram, offset)
    left = (-offset) ** np.arange(degree)
    right = offset ** np.arange(degree)
    bound = r * (
        np.sqrt(abs(left @ gram @ left)) + np.sqrt(abs(right @ gram @ right)) + r
    )
    return {
        "spacing": spacing,
        "delay": delay,
        "order": order,
        "bins": bins,
        "cutoff": cutoff,
        "families": colours,
        "windows": len(weights(order, 2)) * colours,
        "degree_count": degree,
        "half_shift": offset,
        "predicted_real": float(prediction.real),
        "predicted_imag": float(prediction.imag),
        "direct_real": float(held.real),
        "direct_imag": float(held.imag),
        "absolute_difference": float(abs(held - prediction)),
        "quadrature_taylor_bound_before_roundoff": float(bound),
        "home_norm_squared": float(gram[0, 0].real),
    }


def report():
    return {
        "domain": "Prepared regular planar seam with finite frequency sums. The error bound compares two sums on this grid before roundoff. It does not bound the continuum extrapolation.",
        "runs": [
            experiment(spacing=1 / 64, delay=4, order=4, bins=2048),
            experiment(),
            experiment(spacing=1 / 256, delay=20, order=8, bins=4096),
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
