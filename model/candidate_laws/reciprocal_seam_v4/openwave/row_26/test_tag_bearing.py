"""Check the bearing decoder by shooting null geodesics between fixed stations."""

import json
from math import atanh, exp, log, sqrt
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from . import tag_bearing as f

EMIT = -0.1684


def shoot(t, a, b, azimuth):
    def metric(r):
        return (
            1 - r * r - 2 * t * a / r,
            1 - r * r - 2 * t * (b / r + (a - b) * r),
            -2 * r + 2 * t * a / r**2,
            -2 * r + 2 * t * (b / r**2 - a + b),
        )

    def end(s, state):
        return state[0] - f.V

    end.terminal = True

    def run(sine):
        n0, f0, *_ = metric(f.U)
        ell = f.U * sine / sqrt(n0)

        def equations(s, state):
            r, p, _, _ = state
            n, g, dn, dg = metric(r)
            return [
                g * p,
                ell**2 / r**3 - dg * p**2 / 2 - dn / (2 * n * n),
                ell / r**2,
                1 / n,
            ]

        start = [f.U, sqrt((1 - sine**2) / (n0 * f0)), 0, 0]
        sol = solve_ivp(
            equations,
            (0, 1),
            start,
            events=end,
            method="DOP853",
            atol=2e-14,
            rtol=2e-13,
        )
        assert sol.status == 1
        r, p, phi, elapsed = sol.y[:, -1]
        assert p > 0
        sin_out = ell * sqrt(metric(r)[0]) / r
        return phi - azimuth, sin_out, elapsed

    launched = brentq(lambda s: run(s)[0], 0.23, 0.27, xtol=1e-14)
    _, arrived, elapsed = run(launched)
    return launched, arrived, elapsed


def test_positive_negative_and_drift_against_shooting():
    data = json.loads(f.OUT.read_text())
    geom = f.integrals()
    assert data["reference"] == pytest.approx(geom, abs=1e-12)
    az = geom["azimuth"]
    np.testing.assert_allclose(
        shoot(0, 0, 0, az),
        [f.SINE, geom["arrival_sine"], geom["delay"]],
        atol=2e-12,
        rtol=0,
    )
    step = 1e-5
    for timing, angular in zip(
        f.tags.report()["comparisons"], data["controls"], strict=True
    ):
        a, b = timing["A"], timing["B"]
        up, down = [shoot(s * step, a, b, az) for s in (1, -1)]
        assert EMIT + max(up[2], down[2]) < 0.13
        p, q = (log(x / y) / (2 * step) for x, y in zip(up[:2], down[:2], strict=True))
        assert p == pytest.approx(angular["launch"], abs=2e-7)
        assert q == pytest.approx(angular["incidence"], abs=2e-7)
        target = [a, b, *timing["log_clock_drift"]]
        np.testing.assert_allclose(
            f.infer(p, q - p, timing["z"], timing["b"]), target, atol=4e-7
        )
        np.testing.assert_allclose(angular["recovered_AB_drifts"], target, atol=4e-8)
    for row in f.tags.report()["forecasts"]:
        left, right = row["guarded_bins"]
        assert 0.5 * exp(EMIT + atanh(f.U)) > right
        assert 0.5 * exp(0.13 - atanh(f.U)) < left
    assert 0.5 * exp(0.13 + atanh(f.V)) < 0.99


def test_angular_motion_contaminates_length_response():
    ref = f.integrals()
    step = 1e-5
    shift = ref["weight"] * ref["d"]
    plus, minus = [shoot(0, 0, 0, ref["azimuth"] + s * step * shift) for s in (1, -1)]
    p, q = (log(x / y) / (2 * step) for x, y in zip(plus[:2], minus[:2], strict=True))
    # The endpoint moved, but both radii and the geometry stayed fixed.
    np.testing.assert_allclose(f.infer(p, q - p, 0, 0)[:2], [0, -1], atol=2e-8)
