"""A second reader using signed overlaps around all six seats."""

from math import asin, sqrt
import numpy as np
from scipy.linalg import eigh, expm

PHASES = (0.002, 0.004, 0.006)
WEIGHTS = (1.5, -0.6, 0.1)


def acquire(gain, size=12):
    # Build the full oscillator translation, then take its top block, on a
    # larger space than the separate two-seat residual calculation.
    ann = np.diag(np.sqrt(np.arange(1, 2 * size)), 1)
    a = 1 / sqrt(24 * sqrt(5))
    hop = expm(a * (ann.T - ann))[:size, :size]
    shift = np.roll(np.eye(6), 1, axis=0)
    u = np.kron(shift, hop)
    nu = 6 * asin(1 / sqrt(6))
    fixed = np.diag(
        np.repeat([0, 1 / 24] * 3, size) + np.tile(np.arange(size) * nu, 6) + gain
    )
    translate = np.kron(shift @ shift, np.eye(size))
    readings = []
    for angle in PHASES:
        banks = []
        for sign in (-1, 1):
            w = np.exp(1j * sign * angle) * u
            e, v = eigh(fixed - gain * (w + w.T.conj()) / 2)
            same = np.flatnonzero(np.linalg.norm(translate @ v - v, axis=0) < 1e-6)
            assert len(same) >= 6
            vec = v[:, same[:6:2]]
            assert np.all(abs(e[same[:6:2]] - nu * np.arange(3)) < 0.125)
            y = np.imag(np.diag(vec.T.conj() @ w @ vec))
            banks.append([round(float((1 + r) / 2), 14) for r in y])
        readings.append(dict(q=angle, minus=banks[0], plus=banks[1]))
    return readings


def decode(records, gain):
    assert [r["q"] for r in records] == list(PHASES)
    return [
        gain
        * sum(
            w * (r["plus"][n] - r["minus"][n]) / r["q"]
            for w, r in zip(WEIGHTS, records, strict=True)
        )
        for n in range(3)
    ]
