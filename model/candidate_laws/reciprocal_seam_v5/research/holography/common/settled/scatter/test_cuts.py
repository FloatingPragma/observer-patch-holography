"""Four measured-radius preparations and a geometric two-shell identity."""

from collections import Counter
from math import atanh, sqrt

import numpy as np
from scipy.integrate import quad

from . import echo, path, phase

BANK = [
    ((3, 0, 1, 1, 2, 1286), (0, 0, 0)),
    ((1, 2, 3, 1286, 1, 0), (-0.25, -0.25, 0.5)),
    ((2, 3, 0, 1, 1286, 1), (-0.5, -0.5, 0)),
    ((1, 1286, 1, 2, 3, 0), (0.5, 0.5, 0)),
]


def test_measured_axes_and_same_price():
    code = echo.basis(echo.COMPLEMENT)
    for seq, means in BANK:
        visits = phase.word(seq)
        assert Counter(visits) == Counter(phase.word(BANK[0][0]))
        v = echo.strip(visits) @ code
        price, last = echo.budget([echo.LEFT, echo.RIGHT], v)
        assert np.max(abs(price - 2 * echo.ACTIVE)) < 1e-11
        assert np.max(abs(last - v @ np.diag([-1j, -1j, 1]))) < 1e-11
        for axis, mean in zip("XYZ", means, strict=True):
            z = echo.strip(path.analyze(axis)) @ last
            hits = abs(path.BASIS.T @ z) ** 2
            assert (
                np.max(abs(hits[:2].sum(0) - np.array([1, 1, 0]) * (1 + mean) / 2))
                < 1e-11
            )
            assert (
                np.max(abs(hits[2:].sum(0) - np.array([1, 1, 0]) * (1 - mean) / 2))
                < 1e-11
            )


def test_recover_signed_shells():
    def n(r):
        return sqrt(1 - r * r)

    def j(r):
        return 1 / n(r) - atanh(n(r))

    b, r, s = 1 / sqrt(2), 0.75, 0.73
    for a in (0, sqrt(6) / 4):
        g, h = [(1 - n(r) / n(x)) / r for x in (a, b)]
        for p, q in ((1, 0), (0, 1), (1, -1), (-0.2, 0.7)):

            def mass(x, p=p, q=q, a=a):
                return p * (x >= a) + q * (x >= b)

            area = (
                n(r)
                / r
                * quad(lambda x: x * mass(x) / n(x) ** 3, 0, r, points=[a, b])[0]
            )
            length = quad(lambda x: mass(x) / (x * n(x) ** 3), s, r)[0]
            total = length / (j(r) - j(s))
            assert abs((area - h * total) / (g - h) - p) < 1e-12
            assert abs((g * total - area) / (g - h) - q) < 1e-12


def test_two_cuts_with_held_lengths():
    # Reference hemisphere in unit radius. No lapse variation assumed.
    inner, outer = 0.0, 1 / sqrt(2)
    apertures = (0.75, 0.875)

    def n(x):
        return sqrt(1 - x * x)

    def g(r, R):
        return (1 - n(R) / n(r)) / R

    mat = np.array([[g(r, R) for r in (inner, outer)] for R in apertures])
    det = (
        (n(apertures[0]) - n(apertures[1]))
        * (1 / n(outer) - 1 / n(inner))
        / np.prod(apertures)
    )
    assert abs(np.linalg.det(mat) - det) < 1e-13
    slopes = np.array([0.1826510126182251, 0.1145887306317318])
    recovered = np.linalg.solve(mat, slopes)
    assert np.max(abs(recovered - [0.5, -0.5])) < 1e-13
    for (s, t), mass, goal in [
        ((0.3, 0.6), recovered[0], 0.4884615585686932),
        ((0.72, 0.74), sum(recovered), 0.0),
    ]:
        value = quad(lambda x, mass=mass: mass / (x * n(x) ** 3), s, t)[0]
        assert abs(value - goal) < 1e-13
    # The aperture and station tests have no common blind direction.
    blind = np.array([mat[0, 1], -mat[0, 0]])
    assert abs(mat[0] @ blind) < 1e-13 and abs(mat[1] @ blind) > 1e-2
    assert abs(sum(blind)) > 0.1
