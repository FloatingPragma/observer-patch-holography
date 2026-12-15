"""Check the metric derivatives, timing windows and independent sensitivity bases."""

from itertools import product
import json

import numpy as np
import pytest
import sympy as sp

from . import inside_metric as m


def test_from_curvature_in_an_independent_chart():
    t, z, b = sp.symbols("t z b", real=True)
    a = (5 * t + 3 * z) / 4

    def dot(x, y):
        return sp.diff(x, z) * sp.diff(y, z) - sp.diff(x, t) * sp.diff(y, t)

    def box(x):
        return sp.diff(x, z, 2) - sp.diff(x, t, 2)

    def wave(gain, x):
        return gain**2 * box(x) - 2 * gain * dot(gain, x)

    def curvature(gain):
        return 6 * (gain * box(gain) - 2 * dot(gain, gain))

    point = {t: sp.Rational(33, 64), z: sp.Rational(1, 48)}
    assert sp.expand(curvature(a)) == 12
    u = t - sp.Rational(1, 2)
    for p, i in [(0, 2), (0, 4), (0, 6), (-2, 0), (4, 0), (1, 0)]:
        v = a**p * u**i
        # Differentiate the geometric scalar itself, then apply covariant Box.
        direct = sp.factor(sp.diff(curvature(a * (1 + b * v)), b).subs(b, 0))
        values = [float(direct.subs(point))]
        for _ in range(2):
            direct = sp.factor(wave(a, direct))
            values.append(float(direct.subs(point)))
        np.testing.assert_allclose(
            m.derivatives(
                {(p, i): 1}, 1.25, float(a.subs(point)), float(u.subs(point))
            ),
            values,
            atol=1e-10,
            rtol=1e-12,
        )


@pytest.fixture(scope="module")
def data():
    fresh = m.report()
    stored = json.loads(m.OUT.read_bytes())
    for k, v in fresh.items():
        if isinstance(v, (str, int)) or v is None:
            assert v == stored[k]
        else:
            np.testing.assert_allclose(v, stored[k], atol=1e-12, rtol=1e-11)
    return fresh


def test_positive_triggers_and_retarded_normalization(data):
    k, later = np.array(
        [p["coefficients"] for p in json.loads(m.INPUT.read_bytes())["panels"]]
    )
    for r in np.eye(3):
        for a, c in product((-1, 1), repeat=2):
            x = np.r_[m.CENTRE + a / 64, r * c / 8]
            gain = k @ x / np.sqrt(k[0] ** 2 - k[1:] @ k[1:])
            for q in m.Q:
                chance = 0.01 * (k @ x) / ((later - k) @ x) * gain**q
                assert 0 < chance < data["maximum_mixture_weight"] < 0.25
    # Constant near the sphere gives the first derivative of the exact
    # two-background response without varying the endpoint factors.
    x = json.loads(m.INPUT.read_bytes())["panels"][0]["x"]
    assert data["factors"][0] == pytest.approx(1 / (1 + x), abs=1e-13)
    s = 1e-5
    assert m.tails.timelike_tail(24 * s, 1, x) / s == pytest.approx(
        data["predicted_slopes"][0][0], rel=1e-6
    )


def test_finite_windows_and_static_curvature_control(data):
    a, b = data["alpha"], data["beta"]
    for i, j, q in product((-1, 0, 1), (-1, 0, 1), m.Q):
        first = m.tails.EARLY + i * m.APERTURE
        last = m.tails.LATE + j * m.APERTURE
        assert abs((first + last) / 2 - m.CENTRE) < 1 / 128
        assert m.CENTRE - first > 1 / 64 and last - m.CENTRE > 1 / 64
        lam = q * (3 - q)
        exact = 6 * (4 + lam) * m.endpoint_factor(a, b, q, first, last)
        calc = m.comparison(a, b, {(q, 0): 1}, first=first, last=last)
        np.testing.assert_allclose(
            calc, exact * np.array([1, lam, lam**2]), rtol=2e-12, atol=1e-12
        )
    slopes = np.array(data["predicted_slopes"])
    assert np.linalg.matrix_rank(slopes[:3]) == 3
    assert np.all(slopes[-1] == 0)
    # Every worst-case error bound can be saturated by a sign pattern.
    corners = np.array(list(product((-1.0, 1.0), repeat=3)))
    np.testing.assert_allclose(
        np.abs(np.linalg.solve(slopes[:3], corners.T)).max(axis=1),
        data["slope_error_to_coefficient"],
    )


def test_vanishing_lower_powers_and_two_inversions(data):
    jets = np.array(data["power_slopes"])
    np.testing.assert_array_equal(np.tril(jets, -1), np.zeros_like(jets))
    np.testing.assert_allclose(np.diag(jets), data["power_diagonal"], rtol=2e-13)
    for n in (3, 5):
        modes = np.array(
            [
                m.comparison(
                    data["alpha"], data["beta"], {(0, 2 * i + 2): 1}, order=n - 1
                )
                for i in range(n)
            ]
        )
        assert np.all(np.abs(np.diag(modes)) > 1.0)
        assert not np.any(np.tril(modes, -1))
        for i in range(n):
            response = modes[:, i]
            assert np.all(response[i + 1 :] == 0)
            np.testing.assert_allclose(
                np.linalg.solve(modes, response), np.eye(n)[i], atol=1e-9
            )
