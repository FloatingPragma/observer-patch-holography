"""Four measured directions, an algebraic control and radius compensation."""

import json
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import sympy as sp

from . import two_units as u
from . import local_ceiling as c


def test_shifts_by_direct_magnetic_labels():
    # No use of the switch or permutation formulas from u.readings().
    n = u.n
    g = n.basis()[0].T @ n.basis()[0]
    inv = np.rint(360 * np.linalg.inv(g)).astype(int)
    assert np.array_equal(g @ inv, 360 * n.EYE)
    real, _ = n.powers()
    rows = []
    for end in n.REGIONS:
        effects = c.effects(end)
        for units in ({1: 1, 3: 2}, {2: 1}):
            op = inv @ sum(units.get(j, 0) * a for (_, j, _), a in effects.items())
            values = []
            for idx in (1, 5, 2, 4):
                v = real[idx]
                den = 6 * 360 * n.DEN * 42**2
                num = 42 * int((v * op.T).sum()) - int(v.trace()) * int(op.trace())
                values.append(sp.Rational(num, den))
            rows.append(values)
    assert sp.Matrix(rows) == u.coefficients()
    assert u.readings().det() == sp.Rational(-328510585, 487252228571136)
    axes = sp.Matrix(u.axes()["drive_for_unit_step"])
    assert u.coefficients() * axes == sp.eye(4) / 6000
    assert max(u.axes()["one_norms"]) < sp.Rational(55, 1000)
    # Existing rational reference certificate explicitly checks its eigenvalue floor.
    n.preparation()


def test_local_handoff():
    raw = json.loads(u.OUT.read_text())
    result = json.loads(json.dumps(u.report(), default=str))
    trials = result.pop("GHI_through_I_and_V")
    saved = raw.pop("GHI_through_I_and_V")
    mixed = result.pop("GHI_mixture")
    old = raw.pop("GHI_mixture")
    for k in ("rates", "contrasts"):
        np.testing.assert_allclose(mixed[k], old[k], atol=1e-12, rtol=0)
    assert old["independent_area"] is old["independent_volume"] is None
    assert result == raw
    np.testing.assert_allclose(trials["blank"], saved["blank"], atol=1e-13, rtol=0)
    for name, base in (("binary", 2), ("ternary", 3)):
        arm = trials[name]
        assert arm["sector_change"] == saved[name]["sector_change"]
        assert sum(map(sp.Rational, arm["sector_change"])) == 0
        for key in ("plus_minus_difference", "return_and_transmission", "dZ"):
            np.testing.assert_allclose(arm[key], saved[name][key], atol=1e-13, rtol=0)
        assert abs(arm["dZ"] - log(base) / 6000) < 1e-13
        assert (
            min(arm["return_and_transmission"]) > 0
            and sum(arm["return_and_transmission"]) < 1
        )
    a, b = [trials[name]["plus_minus_difference"] for name in ("binary", "ternary")]
    assert a[0] < -4.83e-6 and abs(b[0]) < 1e-14 and a[1] > 2.08e-5 and b[1] < -6.94e-5


def test_blind_mixture_and_gain_control():
    axes = u.axes()
    m = sp.Matrix(axes["drive_for_unit_step"]).row_join(sp.Matrix(axes["fifth_drive"]))
    assert m * sp.ones(5, 1) == sp.zeros(4, 1) and m.rank() == 4
    assert sum(map(abs, m[:, 4])) < sp.Rational(1, 16)
    data = np.array(u.mixture()["rates"])
    dp = u.survey(data)
    np.testing.assert_allclose(
        data.mean(axis=0), u.local_trials()["blank"], atol=1e-13, rtol=0
    )
    assert dp[0, 1] > 1e-5 and dp[1, 1] < -3e-5
    assert abs(dp[1, 0]) < 1e-13 and np.max(abs(dp[2:])) < 1e-13
    assert np.linalg.matrix_rank(dp[:2]) == 2
    mislabelled = data[[1, 0, 2, 3, 4]]
    # The same pooled readings lose the held source prediction if labels are reversed.
    estimate = u.survey(mislabelled) @ u.doors.gains(
        u.doors.rates(u.doors.rc.ordered_gate(), 2)
    )
    assert abs(estimate[0] - log(2) / 6000) > 6e-5


def test_one_direction_and_its_failure_control():
    z = np.log([2, 3])
    for v in ([1, -2], [0, 0], [0, 1], [3, 4]):
        directions = u.response(v)
        np.testing.assert_allclose(directions @ v, 0, atol=1e-14)
        assert np.any(abs(directions @ z) > 0.01)
    assert abs((u.response(z) @ z).item()) < 1e-14
    # A survey allowed two independent units can pass without a movable rim.
    v = np.array([0.0, 1.0])
    a = np.array([1.0, 0.0])
    assert np.allclose(u.response(v) @ (a * log(2) - z), 0)
    # Ratio alone can come very close even with integral marker counts.
    assert abs(1054 / 665 - log(3) / log(2)) < 2e-7


def test_independent_radial_motion_and_curvature_sign():
    # Prescribed smooth constant curvature change, independent finite remeasurement.
    # A pure radius change cancels in the difference, without fitting its amplitude.
    for R in (0.25, 0.5):
        q = sqrt(1 - R**2)

        def volume(r, k):
            return 4 * pi * quad(lambda x: x * x / sqrt(1 - k * x * x), 0, r)[0]

        def area(r):
            return 4 * pi * r * r

        target = volume(R, 1)
        expected = -4 * pi * q / R * quad(lambda x: x**4 / (1 - x * x) ** 1.5, 0, R)[0]
        assert expected < 0
        eps = 1e-3

        def derivative(f):
            # Cancel the quadratic error in a symmetric difference.
            return (8 * (f(eps / 2) - f(-eps / 2)) - f(eps) + f(-eps)) / (6 * eps)

        actual = derivative(
            lambda t: area(
                brentq(lambda r: volume(r, 1 + t) - target, 0.1, 0.7, xtol=1e-15)
            )
        )
        assert abs(actual - expected) < 1e-10
        for k in (0, 1):
            measured = derivative(
                lambda t: area(R + 0.01 * t)
                - 2 * q / R * volume(R + 0.01 * t, 1 + k * t)
            )
            assert abs(measured - k * expected) < 1e-10
