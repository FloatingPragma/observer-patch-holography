"""Check the native receivers, the all-delay margin and the optical implication."""

import json
from math import asin, exp, pi, sqrt

import numpy as np
from scipy.integrate import quad

from . import clock_closure as c
from ..row_26.history_check import compare

DATA = json.loads(c.OUT.read_bytes())


def test_replay_and_conditional_margin():
    compare(c.read(), DATA, ("first_plus", "joint_hit", "branch_norm", "repeat"))
    for name in ("reference", "one_percent"):
        table = DATA["records"][name]
        raw = np.asarray(table["joint_hit"]) / c.UNIT
        r = np.asarray(table["first_plus"]) / c.UNIT
        assert r[1] - r[0] > 0.000217
        assert (r[1] - r[0]) / c.tags.GAIN > 0.0543
        assert max(table["branch_norm"]) / c.UNIT < 0.01185
        weights = np.column_stack([r, 1 - r])
        assert np.min(np.diff(raw.mean(axis=2), axis=-1)[..., 0] / weights) > 0.04
    assert 0.0543 - 4.5 * 0.01185 > 0.00097


def test_second_native_axes_and_no_contact():
    eye = np.eye(3)
    rays = c.tags.port_pulse.rays()
    p, q = rays[:2]
    basis = np.column_stack([p, q, np.cross(p.conj(), q.conj())])
    np.testing.assert_allclose(basis.conj().T @ basis, eye, atol=1e-14)
    change = np.kron(basis, basis)
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    turn = (np.eye(9) + 1j * swap) / (1 + 1j)
    samples = c.endings()
    for k, ray in enumerate((p, q)):
        proj = np.outer(ray, ray.conj())
        test = np.kron(proj, eye)
        for j, sign in enumerate((1, -1)):
            launch = np.kron(eye, eye + np.expm1(1j * sign * pi / 6) * proj)
            np.testing.assert_allclose(
                launch.conj().T @ test @ launch, test, atol=1e-14
            )
            u = turn @ launch @ change
            np.testing.assert_allclose(u.conj().T @ test @ u, samples[k, j], atol=1e-14)
    diff = samples[:, 1] - samples[:, 0]
    assert abs(np.linalg.norm(diff.mean(axis=0)) * sqrt(27) - 4.5) < 1e-12
    assert np.linalg.norm(diff[0]) * sqrt(27) * 0.01185 > 0.0543


def test_clock_and_source_precision():
    def odd(key):
        return 3 - 4 * DATA["records"][key]["repeat"][0] / c.UNIT

    # Independent interval endpoints, including decimal rounding.
    p, u = odd("reference"), odd("uniform")
    err = 4.001e-6
    low, high = p - err, p + err
    small, large = u - p - 2 * err, u - p + 2 * err
    lo = small * c.gap(high) / (190 * 8 * pi)
    hi = large * c.gap(low) / (190 * 8 * pi)
    assert small / (high * (1 - high) * c.gap(low)) > 0.8765
    assert 42 * hi < 0.0004056
    assert 42 * hi / 0.8765 < 0.000463
    # Integrate the angular kernels directly, including the factor b.
    a = quad(lambda x: 0.5 * x / (x * x - 0.25) ** 1.5, 1, 2)[0]
    b = quad(lambda x: 0.125 / (x**2 * (x * x - 0.25) ** 1.5), 1, 2)[0]
    assert lo * (36 * a - 108 * b) > 0.00006986
    nominal = c.gap(p) * (u - p) / (190 * 8 * pi)
    assert (
        abs(
            DATA["prediction"]["eta_L2_times_sweep_floor"] / c.UNIT
            - nominal * (36 * a - 108 * b)
        )
        < 1e-11
    )


def test_geodesic_controls():
    # h inside is increasing from zero to a. Its outer interpolation is
    # increasing too. Beyond 2 a convex combination of two nonnegative
    # mass derivatives gives the third moment with C2 matching.
    a = 5670 / 89
    delta = (162 - 7 * a / 3) * 84 / 125

    def h(x):
        t = x - 1
        return a + delta * (10 * t**3 - 15 * t**4 + 6 * t**5)

    def moment(j):
        def m(x):
            return h(2) * (2 + quad(lambda t: (1 - t) ** j * (1 + j * t), 0, x - 2)[0])

        return quad(lambda x: x * m(x), 2, 3)[0]

    assert moment(10) > 390 > moment(11)
    for d in (0, 2000):

        def n(x):
            return d * (4 * (x - 1) * (2 - x)) ** 3 * (2 * x - 3)

        def flight(e):
            def azimuth(x):
                sine = exp(e * n(x)) / (2 * x)
                return (1 + e * h(x)) * sine / (x * sqrt(1 - sine**2))

            return quad(azimuth, 1, 2)[0] + asin(0.25) - pi / 6

        if d:
            assert n(1.25) + h(1.25) < h(1)
        result = np.array(DATA["synthetic"][str(d)]) / c.UNIT
        np.testing.assert_allclose(result, c.control(d), rtol=0, atol=1e-10)
        np.testing.assert_allclose(result[:2], [18, 162], atol=1e-11, rtol=0)
        e = 1e-7
        assert abs((flight(e) - flight(-e)) / (2 * e) - result[3]) < 1e-7
    assert DATA["synthetic"]["0"][2] == DATA["synthetic"]["2000"][2]
    assert DATA["synthetic"]["0"][3] > 0 > DATA["synthetic"]["2000"][3]
