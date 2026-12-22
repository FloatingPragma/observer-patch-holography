"""Read the phase from receipt fractions, without a supplied step or decay rate."""

from math import pi, sqrt

import numpy as np

from model.candidate_laws.chime.ports import N
from .prediction import axes, components


def phasors(histogram, ratio):
    """Condition on a second move. The peer rate and absolute readiness cancel."""
    estimates = []
    for n in (0, 2):
        v = axes(0)[n]
        low = (N[1] @ v) * N[1]
        x = sqrt(ratio) * (axes(5).conj() @ low)
        y = axes(5).conj() @ (v - low)
        centre = abs(x) ** 2 + abs(y) ** 2
        cross = 2 * x * y.conj()
        matrix = np.stack((cross.real, -cross.imag), axis=1)
        assert np.linalg.matrix_rank(matrix) == 2
        paid = histogram[n, :, :3]
        frequencies = paid / paid.sum(axis=1, keepdims=True)
        rhs = frequencies * centre.sum() - centre
        a, b = np.linalg.lstsq(matrix, rhs.T, rcond=None)[0]
        estimates.append(a + 1j * b)
    return np.mean(estimates, axis=0)


def recover(histogram, times, ratio):
    z = phasors(histogram, ratio)
    steps = 2 * pi * np.arange(65536) / 65536
    alignment = sum((v * np.exp(-1j * (d + 1) * steps)).real for d, v in zip(times, z, strict=True))
    return dict(
        ratio=float(ratio),
        moments=np.stack((z.real, z.imag), axis=1).tolist(),
        step=float(steps[alignment.argmax()]),
    )


def moves(clocks, step, delays, ports=(0, 5)):
    """Use only the first panel's clock calibration and the inferred rotation."""
    ground, upper = clocks[..., 0] / clocks.sum(-1)
    probabilities = np.empty((3, len(delays)))
    for n in range(3):
        high = ground[2 - n]
        low = high * ground[2] / ground[0]
        for j, d in enumerate(delays):
            base, cross = components(n, d, (low, high), ports)
            wave = cross * np.exp(1j * step * (d + 1))
            probabilities[n, j] = upper[1] * (base[1:] + wave.real[1:]).sum()
    return np.stack((probabilities, 1 - probabilities), axis=-1)
