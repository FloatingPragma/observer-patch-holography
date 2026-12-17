"""Angular integration check for the recorded sign family and a smooth vacuum control."""

from itertools import product
from math import sqrt

import numpy as np

from . import reader as r


def icosahedron():
    phi = (1 + sqrt(5)) / 2
    return np.array(
        [
            np.roll([0.0, i, phi * j], k)
            for i, j in product((-1.0, 1.0), repeat=2)
            for k in range(3)
        ]
    ) / sqrt(1 + phi**2)


def check_programs():
    # Validate the *whole* degree-two response by checking the operator,
    # before choosing the source direction or the two interventions.
    v, w, _ = r.panel.design()
    errors = []
    for radius in r.R[1:]:
        designs = []
        for sky in (r.SIX, icosahedron()):
            bank = np.asarray([r.uniform.gate(float(radius) * u, v) for u in sky])
            designs.append((bank * w / float(r.uniform.P)).mean(axis=0))
        errors.append(float(np.max(abs(designs[0] - designs[1]))))
    return max(errors)


def vacuum(radii, sky):
    d = np.array([1.0, 1.0, 0]) / sqrt(2)
    v = np.array([1.0, -1.0, 0]) / sqrt(2)
    sign = (sky @ v) ** 2 - sky[:, 2] ** 2
    z, w = np.polynomial.legendre.leggauss(32)
    t = radii[:, None] * (z + 1) / 2
    p = 1 + t[:, :, None] ** 2 * (sky @ d) ** 2
    tidal = 1.5 / (1 + t) ** 5 * (p * sign).mean(axis=2)
    return ((1 - z) * tidal) @ w / 4


if __name__ == "__main__":
    rs = np.array(list(map(float, r.R[1:])))
    print("transition", check_programs())
    print("six", vacuum(rs, r.SIX))
    print("twelve", vacuum(rs, icosahedron()))
