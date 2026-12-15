"""Check the angular inference against radial geodesics and independent gate counts."""

import json
from math import acos, cos, exp, sin, sqrt, tan

import numpy as np
import pytest
from scipy.integrate import quad

from . import angular_release as a


@pytest.mark.parametrize("u,v", a.BANDS)
def test_comparison(u, v):
    saved = json.loads(a.OUT.read_bytes())
    row = next(item for item in saved["bands"] if item["radii"] == [u, v])
    for trial in row["sweeps"]:
        launch = trial["launch"]
        x = a.read(u, v, launch, 0, "fixed")
        b = u * launch / a.c.q(u)

        def arg(r):
            return acos(b / (r * sqrt(1 + b * b)))

        assert x["azimuth"] == pytest.approx(arg(v) - arg(u), rel=1e-11)
        assert x["arrival_sine"] == pytest.approx(b * a.c.q(v) / v, rel=1e-11)
        assert x["moment"] == pytest.approx(b * (v * v - u * u) / 2, rel=1e-11)
        assert -0.15 < -0.08 < -0.075 + x["flight"] < 0.13
        # Composite midpoint estimate checked against the sharp blank envelope.
        y = tan(arg(v))
        c = b**3 / (1 + b * b)
        bound = 4 * c * y * (1 + y * y) * (2 + 3 * y * y)
        for n, e in zip((16, 32, 64), trial["midpoint_relative"], strict=True):
            assert 0 < e < bound * x["azimuth"] ** 3 / (24 * n * n * x["moment"])
        for key in ("exterior", "wave", "fixed", "scale"):
            z = a.comparison(u, v, launch, key)
            assert z == pytest.approx(trial["geometry"][key], rel=1e-7, abs=1e-8)
            if key == "exterior":
                assert z["inward"] == pytest.approx(1 / (u * v), rel=1e-7)
            if key == "wave":
                other = a.c.response(
                    u, v, lambda x: 0.12 + sin(9 * x), lambda x: 0.7 * cos(6 * x)
                )
                assert [z["z"], z["k"], z["inward"]] == pytest.approx(
                    [other["z"], other["k"], other["inward_mean"]], abs=1e-8
                )
            if key in ("fixed", "scale"):
                assert abs(z["inward"]) < 1e-8

        # Independent integration of initial rest accelerations, no light data.
        def impulse(x):
            return (1 - x * x) * 9 * cos(9 * x) - 2 * x * 0.7 * cos(6 * x)

        assert trial["geometry"]["wave"]["inward"] == pytest.approx(
            quad(impulse, u, v)[0] / (v - u), abs=1e-8
        )
    assert saved["recorded_angular_change"] is saved["measured_attraction"] is None


@pytest.mark.parametrize("u,v", a.BANDS)
def test_stationary_conformal_control(u, v):
    h = 1e-5
    p, m = (a.twin(u, v, 0.5, t) for t in (h, -h))
    assert p["azimuth"] == m["azimuth"] and p["arrival_sine"] == m["arrival_sine"]
    y = a.changes(u, v, p, m, h)
    assert y["z"] == 0
    assert y["k"] == pytest.approx(9 / 8, rel=1e-9)
    assert y["inward"] == pytest.approx((u + v) * 9 / 8, rel=1e-9)

    def power(x):
        bump = sin(np.pi * (x - u) / (v - u)) ** 4

        def deriv(t):
            return (exp(t * bump) ** 3 - 1) * x

        return (deriv(h) - deriv(-h)) / (2 * h)

    assert 2 * quad(power, u, v)[0] / (v - u) == pytest.approx(y["inward"], rel=1e-8)


def test_reject_missing_or_radial_track():
    for u, v, s in ((0.2, 0.25, 0), (0.5, 0.2, 0.1), (0.4, 0.5, 1)):
        with pytest.raises(ValueError):
            a.flight(u, v, s, 0, "fixed")
