"""Replay the two sources, actual links, direct rays and pressure ambiguity."""

import json
from math import asin, log, sqrt

import numpy as np
from scipy.integrate import quad

from ..row_26.history_check import compare
from . import equal_shells as m

DATA = json.loads(m.OUT.read_bytes())
UNIT = DATA["unit"]


def test_record_and_both_origins():
    compare(
        m.read(),
        DATA,
        (
            "angle_slopes",
            "joint_entropy_slope",
            "log_spacing",
            "bend",
            "radial_echo",
            "bend_to_spacing",
            "clock",
            "ratio",
        ),
    )
    _, high, layers, _ = m.w.t.j.prepare()
    _, x, y = m.w.t.c.score_clock.launches()
    a, b = layers
    for key, launch in (("X", x), ("Y", y)):
        d = DATA["contrasts"][key]
        contrast = np.outer(launch, launch) / 10 - high
        for k, u in enumerate((a, b)):
            sample = (
                contrast
                if k == 0
                else contrast[np.ix_(m.w.t.sb.MIRROR, m.w.t.sb.MIRROR)]
            )
            diff = m.w.t.reg.channels(sample)[:, -3:].sum(axis=1)
            expected = np.asarray(d["odd"]) / UNIT - 0.4
            np.testing.assert_allclose(diff, expected, atol=1e-13)
            contrast = u @ contrast @ u.conj().T
        e, p = np.asarray(d["energy_and_pressure_AB"]).mean(axis=0) / UNIT
        spatial = m.w.t.reg.TICKETS * m.w.END[:, None]
        np.testing.assert_allclose(spatial @ e, np.asarray(d["rest"]) / UNIT)
        np.testing.assert_allclose(
            spatial @ p,
            m.w.observations(key)[1] - m.w.observations("odd_pair")[1],
            atol=1e-5,
        )
        if key == "Y":
            assert not p.any()
            assert d["shell_means"] == [96 * UNIT // 10] * 2
        else:
            np.testing.assert_allclose(p, 0.2)
            np.testing.assert_allclose(np.asarray(d["shell_means"]) / UNIT, [12, 21.6])


def test_consistent_interior_and_actual_null_equations():
    mass = 9.6

    def enclosed(x):
        r = min(1, x)
        return mass * (105 / 32) * (r**3 / 3 + 2 * r**5 / 5 - 3 * r**7 / 7)

    for i, v in enumerate([2.4, 16.8, 40.8], 1):
        assert abs(quad(lambda x: x * enclosed(x), 0, i, points=[1])[0] - v) < 1e-10

    def readings(u):
        # u absorbs kappa. Static vacuum exterior. Fixed areal stations.
        def f(x):
            return 1 - 2 * u * mass / x

        def ray(x):
            return 0.5 / (x * x * sqrt(f(1) - f(x) / (4 * x * x)))

        z = sqrt(f(2) / f(1))
        return np.array(
            [
                log(z),
                quad(ray, 1, 2)[0] + asin(z / 4) - asin(0.5),
                sqrt(f(1)) * quad(lambda x: 1 / f(x), 1, 2)[0],
            ]
        )

    step = 1e-6
    slopes = (readings(step) - readings(-step)) / (2 * step)
    target = DATA["conditional_Y"]
    want = [target[k] / UNIT for k in ("log_spacing", "bend", "radial_echo")]
    np.testing.assert_allclose(slopes, want, atol=2e-8, rtol=0)
    lo, hi = target["interval"]["ratio"]
    assert 0.81688 < lo / UNIT < slopes[1] / slopes[0] < hi / UNIT < 0.81855


def test_hidden_pressure_reversal():
    # F = t^5(1-t)^5 with t=x-1. Its third derivative preserves the
    # three pressure moments because their kernels are quadratic on [1,2].
    t = np.polynomial.Polynomial([0, 1])
    f = (t * (1 - t)) ** 5
    g = f.deriv(3)
    for i in (2, 3):
        integral = (g * (i * i - (t + 1) ** 2)).integ()
        assert abs(integral(1) - integral(0)) < 1e-11
    assert 40_000 * 6 / (16 * 2772) > 4.8
    assert 20_000 * 24 / (32 * 2772) > 9.6 * m.K
    for base, power in ((4.8, 0), (9.6 * m.K, 1)):

        def read(x):
            return g(x - 1) / (x * sqrt(x * x - 0.25) ** power)

        assert base - (40_000 if power == 0 else 20_000) * quad(read, 1, 2)[0] < 0


def test_angular_prediction_held_signs():
    for key in ("X", "Y"):
        row = DATA["contrasts"][key]
        w = np.asarray(row["angle_slopes"]) / UNIT
        assert abs(w.sum() + 0.6) < 1e-12
        assert abs(log(2) / 20 - row["joint_entropy_slope"] / UNIT) < 1e-10
        np.testing.assert_allclose(
            row["shell_means"],
            UNIT * (-20 * w[0] - 16 * (w[1] + w[2]) + np.array([0, -16 * w[0]])),
        )
        assert (w[0] == 0) == (key == "Y")
