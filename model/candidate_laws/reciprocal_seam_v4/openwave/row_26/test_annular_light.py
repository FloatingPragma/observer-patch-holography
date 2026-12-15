"""Shoot an independent Hamiltonian ray to the same fixed mirror and back."""

import json
from math import atan2, atanh, cos, exp, sin, sqrt, tan

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from . import annular_light as light


def shoot(mass, tilt, target, scale=1):
    """Local launch energy one. Reverse both spatial momenta at the mirror."""
    u, v = light.U, light.V

    def metric(r):
        f = 1 - r**2 - 2 * mass / r
        df = -2 * r + 2 * mass / r**2
        lapse = scale * exp(tilt * mass * r) * sqrt(f)
        return f, df, lapse, df / (2 * f) + tilt * mass

    f0, _, a0, _ = metric(u)

    def segment(start, angular, stop):
        def equations(_, y):
            r, p, _, _ = y
            f, df, lapse, rate = metric(r)
            return (
                f * p,
                -df * p * p / 2 - a0 * a0 * rate / lapse**2 + angular**2 / r**3,
                angular / r**2,
                a0 / lapse**2,
            )

        def finish(_, y):
            return y[0] - stop

        finish.terminal = True
        result = solve_ivp(
            equations,
            (0, 0.3),
            start,
            events=finish,
            method="DOP853",
            atol=1.0e-14,
            rtol=2.0e-13,
        )
        assert result.status == 1
        return result.y_events[0][0]

    def outbound(angle):
        return segment([u, cos(angle) / sqrt(f0), 0, 0], u * sin(angle), v)

    theta = brentq(lambda a: outbound(a)[2] - target, 0.3, 0.55, xtol=1e-14)
    r, p, phi, time = outbound(theta)
    fv, _, _, _ = metric(r)
    arrival = atan2(u * sin(theta) / r, sqrt(fv) * p)
    assert p > 0
    _, p_back, miss, total = segment((r, -p, phi, time), -u * sin(theta), u)
    assert abs(miss) < 2e-12 and p_back < 0 and abs(total - 2 * time) < 2e-12
    assert -0.20 < light.EMISSION < light.EMISSION + scale * total < 0.20
    return np.array([theta, arrival, a0 * total])


@pytest.mark.parametrize("tilt", [0.0, 1.0])
def test_round_trip_and_tilt(tilt):
    result = light.transfer(tilt)
    target = result["angle"]
    base = shoot(0, tilt, target)
    np.testing.assert_allclose(base, result["blank"], rtol=1e-12)
    # A constant rescaling of static coordinate time cannot alter any reading.
    np.testing.assert_allclose(
        shoot(1.0e-5, tilt, target, 2), shoot(1.0e-5, tilt, target), rtol=1e-12
    )
    for eps in (1.0e-5, 5.0e-6):
        slope = (shoot(eps, tilt, target) - shoot(-eps, tilt, target)) / (2 * eps)
        np.testing.assert_allclose(slope, result["slopes"], rtol=1e-7, atol=0)
    assert result["slopes"][0] < result["slopes"][1] < 0 < result["slopes"][2]


def test_sources_and_independent_discriminator():
    expected = light.report()
    saved = json.loads(light.OUT.read_text())
    assert expected["compact_sha256"] == saved["compact_sha256"]
    assert -0.20 < expected["emission"] < expected["blank_return_deadline"] < 0.20
    assert light.pulse.M0 * (1 - exp(0.20 - atanh(light.U))) > max(light.pulse.WIDTHS)
    for name, row in expected["arms"].items():
        assert row["predicted_last"] == pytest.approx(row["held_last"], abs=5e-12)
        np.testing.assert_allclose(
            row["eta_slopes"], saved["arms"][name]["eta_slopes"], rtol=1e-12
        )
    wide, narrow = [np.array(row["eta_slopes"]) for row in expected["arms"].values()]
    np.testing.assert_allclose(2 * wide, narrow, rtol=1e-12)
    x, y, _ = expected["transfer"]["blank"]

    def observable(slopes):
        return (slopes[1] / tan(y) - slopes[0] / tan(x)) / slopes[2]

    direct = observable(wide)
    assert direct == pytest.approx(observable(narrow), rel=1e-12)
    control = observable(expected["tilt_one_slopes"])
    assert direct * 1.03 / 0.97 < control * 0.97 / 1.03
    assert direct == pytest.approx(1.318048, abs=1e-6)
    assert control == pytest.approx(1.531477, abs=1e-6)
