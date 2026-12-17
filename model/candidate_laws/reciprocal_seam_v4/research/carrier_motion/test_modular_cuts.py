"""Independent checks of the scalar and the optical response."""

from math import sqrt

import numpy as np
import pytest

from . import modular_cuts as v
from . import pencil_inverse as p
from .test_motion import same, saved


def test_two_planar_observables_and_one_angular_current():
    # Positive-frequency comparison including the normal phase. The
    # cross spectrum must vanish, even at grazing incidence.
    k = 2.3
    for u in [1e-5, 0.1, 0.3, 0.9, 1.0]:
        q = k * u
        mat = np.array([[1, -1j / q], [1, 1j / q]]) / 2
        out = mat @ np.diag([1 / q, q]) @ mat.conj().T
        assert np.allclose(out * (k * q), k / 2 * np.eye(2), atol=1e-14, rtol=0)
        z = -0.6
        assert np.allclose(
            np.exp(1j * q * z * np.array([1, -1])) @ mat,
            [np.cos(q * z), np.sin(q * z) / q],
        )


def test_trigger_rest_chart_and_held_correlations():
    result = v.make()
    same(result, saved("modular_cuts"))
    src = saved("six_cuts")
    for f, part in result["fields"].items():
        assert part["positive_margin"] > 0.99993
        assert 0.999913 < part["curvature"] < 0.999914
        assert part["largest_spare_error"] < 3e-12
        assert part["largest_chord_error"] < 0.000097
        assert part["rounding_error"] < 1.4e-9
        key = src["panels"][f]
        raw = np.array(key["input_words_and_calibration"])
        z = raw[:, 4:8]
        # Use all eight to cross-check. At the recorded resolution
        # the last four vary along only one spatial direction.
        assert np.linalg.matrix_rank(z[4:], tol=1e-9) == 2
        beta = np.linalg.lstsq(z, 2 * raw[:, 8], rcond=None)[0]
        assert np.max(abs(beta - part["gain"])) < 1e-9
        err = np.array(
            [[x["minus_gain"], x["spare_chord_error"]] for x in part["resolution"]]
        )
        assert np.all((err[:-1] / err[1:] > 3.6) & (err[:-1] / err[1:] < 4.4))
        assert np.all(err[-1] > 1e-5)
        # Detector vanishing or changing sign on one ray.
        raw[:4, 8] = z[:4] @ np.array([1, 0, 0, 2]) / 2
        with pytest.raises(ValueError, match="positive"):
            v.gain(raw)


def test_two_centres_and_planar_ambiguity():
    # Direct dilation of the angular arguments and change of centre.
    n = p.rays((1 + sqrt(5)) / 2)
    n /= np.linalg.norm(n, axis=1)[:, None]

    def move(m, y, b, k):
        dest = k * (y + b) - b
        assert np.allclose(k * m + n @ (dest + b), k * (m + n @ (y + b)))
        return k * m, dest

    m = 2.0
    y = np.array([0.2, -0.1, 0.3])

    def alternative(t, q):
        return t + q[2] ** 2 / t

    for i, b in enumerate(0.12 * np.vstack([np.zeros(3), np.eye(3)])):
        k = 1.25
        t, w = move(m, y, b, k)
        assert (abs(alternative(t, w) - k * alternative(m, y)) < 1e-12) == (i < 3)
        r, u = move(t, w, np.zeros(3), 1 / k)
        assert r == m and np.allclose(u, y + (1 - 1 / k) * b)


def test_oblique_from_independent_geodesic_deviation():
    # Compute both transverse Jacobi lengths for locally constant
    # curvature components. No measured flight or source strength enters.
    def length(pencil, l):
        if pencil == 0:
            return l
        r = sqrt(abs(pencil))
        return (np.sin if pencil > 0 else np.sinh)(l * r) / r

    for a, b, x, y in [(1, 1, 1, 1), (3, 0, 0, 3), (3, -1, -1, 3), (1, 3, 4, 7)]:
        biv = np.diag([-a, -b, -b, x, x, y])

        def optical(c, biv=biv):
            s = sqrt(1 - c * c)
            k = np.array([1, c, s, 0])
            col = np.array([p.wedge(k, t) for t in ([0, -s, c, 0], [0, 0, 0, 1])])
            return np.diag(col @ biv @ col.T)

        e = optical(1 / sqrt(5))
        delta = e.sum() - optical(1.0).sum()
        l = 0.0005
        shape = np.log(length(e[0], l) / length(e[1], l)) / l**2
        assert abs(shape - delta / 6 - 4 * (a - b) / 15) < 5e-8
        if x == b and y == a:
            assert abs(delta) < 1e-12
            assert abs(shape - 4 * (a - b) / 15) < 5e-8
