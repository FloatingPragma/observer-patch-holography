"""Replay the weighted signs and vary the metric directly in the radial plane."""

import json

import numpy as np
import pytest
import sympy as s

from . import sky_tensor as a


def test_signed_comparisons():
    stored = json.loads(a.OUT.read_text())
    for trial, old in zip(a.report()["launches"], stored["launches"], strict=True):
        np.testing.assert_allclose(trial["centre"], trial["aperture"], atol=1e-11)
        L, E, H = trial["corrected"]
        for data, saved in zip(trial["surveys"], old["surveys"], strict=True):
            r, t = data["radius"], data["epoch"]
            np.testing.assert_allclose(
                data["moments"],
                [t * L / r, (t * L - E) / r**2, (t * L - 2 * E + H / t) / r**3],
                atol=1e-11,
            )
            np.testing.assert_allclose(data["moments"], saved["moments"], atol=1e-11)
            assert abs(data["energy"] - E) < 3e-11
        q = trial["geometric_control"]
        assert q["inverse_max"] < 10
        np.testing.assert_allclose(q["coefficients"], [2, 1, -1, 0], atol=3e-12)
        np.testing.assert_allclose(q["held"], 0, atol=3e-12)
        assert abs(q["twin_delta"][0]) < 1e-12 and q["twin_delta"][1] > 0.24
    with pytest.raises(ValueError):
        a.survey(1 / 80, 0, 0.5, 0.01)


def test_radial_metric():
    # Jacobian of u=log m, w=r−tρ. Invert the 2x2 block before projection.
    m, r, A, B, C, D, E, L, H = s.symbols("m r a b c d E L H", positive=True)
    mu = m * L
    P, V, Q = mu / r, (mu - E) / r**2, (mu - 2 * E + H / m) / r**3
    rho = r * (B * P + D * (P - Q) / 2)
    g = s.diag(-1, 1)
    dg = s.Matrix([[2 * A * P, C * V], [C * V, 2 * (B * P + D * Q)]])
    J = s.Matrix([[1, 0], [r, 1]])
    K = s.Matrix([[0, 0], [-m * s.diff(rho, m) - rho, -s.diff(rho, r)]])
    G = J.T * g * J
    h = J.T * dg * J + J.T * g * K + K.T * g * J
    M = (G.inv() * h * G.inv())[1, 1] * r / 2
    assert s.expand(M - a.mass_row([L, E, H], m, r) @ [A, B, C, D]) == 0
    xi = -B * mu / r
    change = s.Matrix([[m * s.diff(xi, m), s.diff(xi, r)], [0, 0]])
    fixed = h.subs({D: 0, C: -B, A: 2 * B}) - G * change - change.T * G
    assert s.simplify(
        fixed - B * E * s.Matrix([[2 / r, 1 / r**2], [1 / r**2, 0]])
    ) == s.zeros(2)
    t = s.Symbol("t")
    static = G + t * fixed
    assert s.simplify(s.diff(static.det(), t).subs(t, 0)) == 0
    F = -static[0, 0]
    assert s.simplify(s.diff(F, r, t) * r**2 / 2 - B * E) == 0


def test_null_additions_and_distinct_calibrations():
    m = s.symbols("t1:4", positive=True)
    r, v, H, L, E = s.symbols("r v H L E", positive=True)

    def diff(t, x):
        return a.mass_row([L, E, H], t, x) - a.mass_row([L, E, H], m[1], x)

    contrasts = s.Matrix(
        [diff(m[0], r).tolist(), diff(m[2], r).tolist(), diff(m[2], v).tolist()]
    )
    assert contrasts.nullspace() == [s.Matrix([-2, -1, 1, 0])]
    assert all(
        s.Matrix([contrasts.row(i), contrasts.row((i + 1) % 3)]).rank() == 2
        for i in range(3)
    )
    # One tag-weighted response is independently stationary but breaks equality.
    from . import sky_clock

    assert sky_clock.mass(0.375, 1, 0.5) != sky_clock.release(0.375, 1, 0.5)
