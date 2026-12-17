"""Check constants and detector identities in Section 17.

These checks use no sampled lattice vacuum. They are not measurements of
a running coupling, of a continuum interaction, or of a spectral gap.
"""

import json
from fractions import Fraction as F

import numpy as np
from colour_probe import dagger, generators
from scipy.linalg import expm

BASIS = np.asarray(list(generators()))
DELTA = F(1, 10**13)


def bounds():
    """Rational bounds use 3 < pi and pi^2 < 10."""
    s = F(1, 4)
    a = 1 + (1 - s) ** 2
    lower11 = (1 - 2 * s**2 / a) / (1 + (1 + s) ** 2) ** 2
    upper21 = 1 / (1 + (2 - s) ** 2) ** 2
    upper12 = 1 / (4 + (1 - s) ** 2) ** 2
    x, y, z = F(140, 1000), F(61, 1000), F(49, 1000)
    assert lower11 > x and upper21 < y and upper12 < z
    sigma4 = F(15, 14) * F(45, 4) * 10**8 / 9**2
    m = 16000
    assert sigma4 < (m // 4) ** 2
    contrast = 4 * (x**2 - y**2 - z**2) / (100 * m**2 * F(5, 4) ** 10)
    assert contrast > 2 * DELTA
    retained = 3 * DELTA / 4
    mass = 2 * (retained - DELTA / 2 / 4)
    assert mass - DELTA / 4 >= DELTA
    return {
        "coefficient_floor": F(5, 24) * (1 - F(8, 9)) / 2,
        "pi2_c11_lower": lower11,
        "pi2_c21_upper": upper21,
        "pi2_c12_upper": upper12,
        "sigma4_upper": sigma4,
        "free_contrast_lower": contrast,
        "contrast_calibration": DELTA,
        "band_mass_lower_before_momentum_cut": mass,
        "one_site_lag_1_lower": retained / 2,
        "one_site_lag_2_lower": 4 * (retained / 2) ** 2,
    }


def coefficients(c):
    """Bilinear term in the mixed link difference."""
    return np.einsum("ij,ajk,bki->ab", c, BASIS, BASIS).imag


def split_norm(c):
    """Evaluate the sum of squares via the two Hermitian parts."""
    a = (c + dagger(c)) / 2
    b = (c - dagger(c)) / (2j)
    a0 = a - np.trace(a) * np.eye(3) / 3
    b0 = b - np.trace(b) * np.eye(3) / 3
    return (
        3 * np.linalg.norm(a0) ** 2 / 8
        + 5 * np.linalg.norm(b0) ** 2 / 24
        + 2 * np.trace(b).real ** 2 / 9
    )


def corner(t, w, g, shared=True):
    """Four settings on each pair of axes. Independent terms cancel."""
    delta = np.array([expm(1j * g * x) for x in BASIS])
    out = np.empty((8, 8))
    eye = np.eye(3)

    def value(x, y):
        z = x @ w @ dagger(y) if shared else x @ w + w @ dagger(y)
        return np.trace(t @ z).imag

    for a, x in enumerate(delta):
        for b, y in enumerate(delta):
            out[a, b] = (
                value(x, y) - value(x, eye) - value(eye, y) + value(eye, eye)
            ) / g**2
    return out


def sine_kernel(t):
    return 6 * t / (np.pi * (1 + t**2) * (4 + t**2))


def report():
    t = BASIS[-1]
    w = expm(1j * (BASIS[1] + BASIS[2] - BASIS[4]))
    target = coefficients(w @ t)
    target_sq = float(np.sum(target**2))
    # Rotate the second generator through W in the actual two-link word.
    axes = w @ BASIS @ dagger(w)
    expected = np.einsum("ij,ajk,bki->ab", w @ t, BASIS, axes).imag
    return {
        "scope": "Section 17 analytic constants and one prescribed SU(3) corner. No vacuum data.",
        "bounds": {k: str(v) for k, v in bounds().items()},
        "mixed_coefficient_square": target_sq,
        "two_link_errors": [
            {
                "g": g,
                "shared": float(np.linalg.norm(corner(t, w, g) - expected)),
                "separate": float(np.linalg.norm(corner(t, w, g, False))),
            }
            for g in (0.125, 0.03125, 0.0078125)
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
