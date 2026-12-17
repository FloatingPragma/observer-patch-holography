"""The numerical curves are conditional tests of the theorem's domain."""

import json
from math import acos, pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from . import optical_ray as r


@pytest.mark.parametrize("m", [-0.02, 0, 0.011, 0.06, 0.13])
@pytest.mark.parametrize("l", [-0.01, 0, 0.04])
def test_green_identity_and_held_geometry(m, l):
    # Distinct from the forward code, use Binet's second-order scalar equation.
    q = 0.9
    data = r.survey(m, l, impact=q, gain=0.7)
    a, b, c = [s["azimuth"] for s in data[1:]]
    orbit = solve_ivp(
        lambda phi, y: (y[1], -y[0] + 3 * m * y[0] ** 2),
        (0, c),
        [1, -sqrt(1 / q**2 - 1 + 2 * m + l)],
        rtol=1e-12,
        atol=1e-14,
        dense_output=True,
        method="DOP853",
    )
    assert orbit.success and 0 < a < b < c < pi
    np.testing.assert_allclose(
        orbit.sol([0, a, b, c])[0], r.INVERSE, atol=2e-12, rtol=0
    )

    def u_w(phi):
        u, velocity = orbit.sol(phi)
        return -q * u * velocity

    moment = sin(b - a) * quad(lambda t: sin(t) * u_w(t), 0, a)[0]
    moment += sin(a) * quad(lambda t: sin(b - t) * u_w(t), a, b)[0]
    d = r.harmonic(*data[:3])
    assert moment > 0 and abs(d - 6 * m * moment) < 1e-12
    if m:
        assert d * m > 0
    else:
        assert abs(d) < 1e-13
    np.testing.assert_allclose(r.infer(data[:3]), (m, l, 0.7), atol=1e-12, rtol=0)
    held = r.forecast(data[:3], [c])[0]
    np.testing.assert_allclose(
        held,
        [acos(-q * orbit.sol(c)[1]), data[3]["spacing"], data[3]["echo"]],
        atol=1e-10,
        rtol=0,
    )


def test_sign_error_does_not_require_a_time_standard():
    data = r.survey(0.06, 0.04)
    for i, s in enumerate(data):
        s["spacing"] *= i + 1
    assert r.harmonic(*data[:3]) > 0.00368
    assert abs(r.infer(data[:3])[0] - 0.06) > 0.01
    # No statement is made about a radial pulse or a repeated shell.
    data[0]["angle"] = 0
    with pytest.raises(ValueError):
        r.ranges(data)
    with pytest.raises(ValueError):
        r.infer([data[1]] * 3)


def test_linear_term_and_record():
    arms = json.loads(r.OUT.read_bytes())["arms"]
    for cell, ref in zip(arms, r.report()["arms"], strict=True):
        assert cell["name"] == ref["name"]
        for key in [
            "synthetic",
            "fitted",
            "sign_statistic",
            "held_error",
            "length_from_first_echo",
            "held_echo_error",
        ]:
            np.testing.assert_allclose(cell[key], ref[key], atol=2e-11, rtol=0)
        for row, other in zip(cell["stations"], ref["stations"], strict=True):
            np.testing.assert_allclose(
                [row[k] for k in other], list(other.values()), atol=2e-11, rtol=0
            )
        if cell["name"] == "linear":
            assert abs(cell["sign_statistic"]) < 1e-12
            assert abs(cell["held_error"][0]) > 0.03
            assert abs(cell["held_error"][1]) > 0.037
            assert abs(cell["held_error"][2]) > 0.19
            assert cell["fitted"][0] < -0.017
            assert 0.1524 < abs(cell["held_echo_error"]) < 0.1525
        else:
            assert np.max(np.abs(cell["held_error"])) < 1e-10
            assert abs(cell["held_echo_error"]) < 1e-10
            assert abs(cell["length_from_first_echo"] - 1) < 1e-10
