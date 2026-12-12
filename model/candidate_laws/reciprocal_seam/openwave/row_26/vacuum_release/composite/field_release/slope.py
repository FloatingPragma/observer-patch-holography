"""First advancing-field visibility and radial velocity on the mesh limit."""

from math import pi, cos, sin, cosh, exp
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre
from ...boundary import G
from ..measure import ETA, Z


def flat(order):
    q, w = roots_legendre(order)
    q = (1 + q) * pi
    w = w / 2
    lam = 6 - 2 * (np.cos(q) + np.cos(q[:, None]) + np.cos(q + q[:, None]))
    return float(w @ np.sqrt(lam / (1 - lam / 36)) @ w) / 3


def angular():
    p = 6 / 5

    def moment(k):
        return quad(
            lambda u: -p
            * sin(p * pi)
            / (pi * (cosh(p * u) - cos(p * pi)) * cosh(u / 2) ** k),
            0,
            80,
            epsabs=1e-14,
        )[0]

    return moment(1), moment(3)


def prediction():
    k = flat(384)
    assert abs(k - flat(256)) < 1e-10
    a, b = angular()
    T = exp(-k / 648)
    M = 3 * G * T / (16 * 648)
    return dict(
        flat_cost=k,
        visibility=T,
        A=a,
        B=b,
        phase_gap_deficit=12 * ETA / Z * cos(1 / 108) * M * (a - b / 2),
        inward=ETA / (4 * Z) * sin(1 / 108) * M * (3 * a - 9 * b / 4),
    )


if __name__ == "__main__":
    print(prediction())
