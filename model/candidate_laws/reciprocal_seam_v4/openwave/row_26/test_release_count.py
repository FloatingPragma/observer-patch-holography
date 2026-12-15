"""Compare measured clock and gate formula with independent geodesic motion."""

import json
from math import cos, exp, sin

import numpy as np
import pytest
from scipy.integrate import quad

from . import release_count as a


def test_any_static_profile():
    def n(x):
        return 0.12 + sin(9 * x)

    def p(x):
        return 0.7 * cos(6 * x)

    def acceleration(x, t):
        # Starting at rest, d²x/ds²=−Γˣ_tt /(−g_tt).
        f = (1 - x * x) * exp(2 * t * p(x))
        return f * (x / (1 - x * x) - 9 * t * cos(9 * x))

    for u, v in a.BANDS:
        result = a.response(u, v, n, p)
        h = 1e-5
        value = quad(lambda x: acceleration(x, -h) - acceleration(x, h), u, v)[0] / (
            2 * h * (v - u)
        )
        assert result["inward_mean"] == pytest.approx(value, abs=1e-8)
        shifted = a.response(u, v, lambda x: n(x) + 10, p)
        assert shifted["inward_mean"] == pytest.approx(value, abs=1e-8)
        errors = []
        for t in (0.01, 0.001, 0.0001):
            z, k = a.read(u, v, lambda x: t * n(x), lambda x: t * p(x))
            observed = a.mean(u, v, z, k)
            direct = quad(lambda x: x - acceleration(x, t), u, v)[0] / (v - u)
            errors.append(abs(direct - observed))
        assert np.all(np.array(errors[1:]) < 0.012 * np.array(errors[:-1]))


def test_actual_inverse_square_integral_and_receipt():
    r = a.report()
    saved = json.loads(a.OUT.read_text())
    assert r["incoming_sha256"] == saved["incoming_sha256"]
    assert (
        r["recorded_count_change"]
        is r["recorded_spacing_change"]
        is r["measured_gravity"]
        is None
    )
    for b, c in zip(r["bands"], saved["bands"], strict=True):
        u, v = b["radii"]
        for y, z in zip(b["localized"], c["localized"], strict=True):
            e = y["energy"]

            def log_slope(x, e=e):
                return -e / (4 * x * (1 - x * x))

            expected = quad(lambda x: e / (4 * x * x), u, v)[0] / (v - u)
            x = a.response(u, v, log_slope, log_slope)
            assert x["inward_mean"] == pytest.approx(expected, rel=1e-10)
            for key, val in x.items():
                assert y["eta_" + key] == pytest.approx(val, rel=1e-10)
                assert z["eta_" + key] == pytest.approx(val, rel=1e-10)
        assert b["both_inside"]["inward_mean"] == pytest.approx(0, abs=1e-9)
        assert b["unchanged"]["inward_mean"] == pytest.approx(0, abs=1e-9)
    left, right, total, near, far = r["bands"]
    for y, z in zip(near["localized"], far["localized"], strict=True):
        assert y["eta_inward_mean"] == pytest.approx(4 * z["eta_inward_mean"])
    assert left["localized"][0]["eta_inward_mean"] == pytest.approx(
        2 * right["localized"][0]["eta_inward_mean"]
    )
    assert total["clock_inside"]["inward_mean"] == pytest.approx(0.5)
    assert total["ruler_inside"]["inward_mean"] == pytest.approx(-0.5)
    for name in ("clock_inside", "ruler_inside"):
        assert total[name]["z"] == 0


def test_scoring_neither_count_nor_clock_alone():
    u, v = 0.25, 0.5

    # Equal fractional changes of lapse and radial gradient, fixed gate count.
    def n(x):
        return x - u

    def zero(_):
        return 0.0

    z = a.response(u, v, n, n)
    assert z["k"] == pytest.approx(0, abs=1e-9)
    assert z["inward_mean"] == pytest.approx(0.75)
    fixed = a.response(u, v, zero, n)
    assert fixed["z"] == 0 and abs(fixed["inward_mean"]) > 0.01
    with pytest.raises(ValueError):
        a.read(v, u, n, n)


def test_both_doubled_bands_fit():
    from math import atanh

    for u, v in a.BANDS[-2:]:
        assert -0.15 < -0.08 < -0.075 < -0.075 + atanh(v) - atanh(u) < 0.13
        assert 0.01 < 0.5 * exp(-0.15 - atanh(v))
        assert 0.5 * exp(0.13 + atanh(v)) < 0.99
        assert 0.5 * exp(-0.15 + atanh(u)) > 0.5125
        assert 0.5 * exp(0.13 - atanh(u)) < 0.4875
