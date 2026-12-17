"""Mode detector on a finite projection of the negative-frequency preparation.

The Fourier box is a basis of the terminal reader on an interval of the line.
No last-to-first contact acts on the v4 path. The determinants come after
the fixed-particle transport limit. They are separate from the collision data.
"""

import json

import numpy as np
from scipy.linalg import expm


def pulse(points, charges, delta, length, cutoff):
    """One chiral current integral. Remove the constant mode."""
    modes = np.arange(-cutoff, cutoff)
    diff = modes[None, :] - modes[:, None]
    k = 2 * np.pi * diff / length
    out = np.zeros_like(k, complex)
    for x, q in zip(points, charges, strict=True):
        out += (q / np.sqrt(2)) * np.exp(1j * k * x)
    out *= np.exp(-delta * np.abs(k) / 2) / (1j * np.where(diff == 0, 1, diff))
    np.fill_diagonal(out, 0)
    return out


def visibility(points, charges, delta, length, cutoff, control=False):
    # Equal-time product. Opposite chiralities give conjugate amplitudes.
    matrix = pulse(points, charges, delta, length, cutoff)
    u = expm(-1j * matrix)
    occupied = 0 if control else cutoff
    return abs(np.linalg.det(u[:occupied, :occupied])) ** 2


def ratio(delta, length, cutoff, control=False):
    def read(x, m):
        return visibility(x, m, delta, length, cutoff, control)

    abcd = read([0, 1, 3, 4], [1, 1, -1, -1])
    ac = read([0, 3], [1, -1])
    bd = read([1, 4], [1, -1])

    def chord(x):
        return abs(1 - np.exp(2 * np.pi * (-delta + 1j * x) / length))

    return {
        "delta": delta,
        "length": length,
        "cutoff": cutoff,
        "four": abcd,
        "ac": ac,
        "bd": bd,
        "measured": abcd / (ac * bd),
        "prediction": chord(1) ** 2 / (chord(2) * chord(4)),
    }


if __name__ == "__main__":
    bank = [
        (0.4, 24, 64),
        (0.2, 32, 128),
        (0.2, 32, 256),
        (0.1, 48, 512),
        (0.1, 48, 768),
    ]
    print(
        json.dumps(
            {
                "ratios": [ratio(*args) for args in bank],
                "empty": ratio(*bank[0], control=True),
            },
            indent=2,
        )
    )
