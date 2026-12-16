"""Integrate the two hypothetical normal Jacobi arms without linearizing."""

from math import log
import json
import numpy as np
from scipy.integrate import solve_ivp

from . import normal_focus as f


def factor(a, b, alpha):
    def fun(t, y):
        k = -alpha * 0.75 * (1 - 9 * (t * t + 0.75) / 35) / 25
        return [y[1], -k * y[0]]

    sol = solve_ivp(fun, (a, b), [0.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-14)
    assert sol.success and min(sol.y[0][1:]) > 0
    return sol.y[0, -1] / (b - a)


def test_ray_and_held_arms():
    rec = json.loads(f.OUT.read_text())
    p = rec["geometric_trial"]
    for sign in (1, -1):
        a = sign * p["trial_amplitude"]
        shift = sum(log(factor(x, y, a)) for x, y in [(-1, 2), (-2, 1)]) - sum(
            log(factor(x, y, a)) for x, y in [(-2, -1), (1, 2)]
        )
        assert abs(shift - sign * p["predicted_log_shift"]) < p["linear_error"]
        assert abs(shift) > 2 * p["error_on_log_shift"]
    assert rec["flat_ratio"] == 81 and 16 < rec["front_ratio"] < 16.001
    for delay, which in [(0, "front"), (3, "later")]:
        for key, r in f.observed(delay).items():
            assert abs(r["log_shift"] - rec[which][key]["log_shift"]) < 1e-12
            if not delay:
                assert abs(r["log_shift"]) < 1e-12
    assert rec["later"]["F+"]["log_shift"] > 0.015
    assert rec["later"]["R+"]["log_shift"] < -0.004
    assert rec["later"]["control"]["log_shift"] > 0.007
    s = f.launches()
    a, b, c = [np.vdot(f.n.Q, s[k] - s["blank"]).real for k in ("F+", "R+", "control")]
    np.testing.assert_allclose(
        [a, b, c], [1632 / 2**20, 1632 / 2**20, 0], atol=1e-14, rtol=0
    )
