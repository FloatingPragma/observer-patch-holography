"""Local scalar signs on the same blind preparations as the count comparison.
The integration uses two planar legs, including the angular integral, before
the square or fourth reading. No position, velocity or count enters.
"""

import json
from math import sqrt

import numpy as np
from scipy.special import j0, j1, roots_legendre

from . import seam_count_source as bank

N = 2**46
SEED = 20261216980


def means(t, x, y, order=144):
    r, w = roots_legendre(order)
    r = 20 * (1 + r)
    h = 20 * w * np.exp(-(1.25 + 1j * t) * r)
    rho = np.hypot(x, y)
    # The covariance of one leg is 1/sqrt(S). A planar dipole differentiates
    # either of two identical factors. The fourth sign uses four factors.
    d = h @ j0(r * rho)
    s = 4j * sqrt(2) * d * (h @ (r * j1(r * rho))) / rho if rho else 0
    return np.array([[2 * d**2, x * s, y * s, 0], [0, 0, 0, 4j * sqrt(2) * d**4]])


def make():
    rng = np.random.default_rng(SEED)
    a = bank.inputs()
    out = {}
    for home, base, epochs in (("L", 0, [0, 64]), ("R", 3.25, [256, 448])):
        readings = []
        for mark in epochs:
            for dx, dy, s in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                coord = base + (dx if home == "L" else -dx)
                mean = 2 * (a @ means(mark / 128, coord, dy)[s]).real
                # Gaussian variance at temporal smoothing 1/4 is 4 or 32.
                visibility = np.exp(-(32 if s else 4) / 128)
                signs = visibility * np.sin(mean / 8)
                readings.append(
                    {
                        "mark": mark + bank.SHIFT[home],
                        "offset": [dx, dy],
                        "power": 4 if s else 2,
                        "plus": rng.binomial(N, (1 + signs) / 2).tolist(),
                    }
                )
        out[home] = readings
    return {
        "seed": SEED,
        "shots": N,
        "width": 0.25,
        "domain": "Local signed means on calibrated limiting Gaussian fields. Matched hidden preparation labels across tests.",
        "readings": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
