"""Bound the stationary profile inverse and challenge its source assumptions."""

import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
import pytest

from . import static_profile as s
from ...runner import check

DATA = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())


def test_response_and_held_prediction():
    check(s.read(), DATA)
    g = DATA["exchange"]
    for record in DATA["observations"]:
        n = record["n"]
        fine = s.c.probe(n, True)
        for key in ("broad", "fine", "held"):
            r = record[key]
            u = np.array(r["wave"])
            d = []
            for arm in r["arms"]:
                assert arm["swap_reject"] < 1e-13
                a = s.invert(np.array(arm["profile"]), np.array(arm["odd"]), g)
                assert max(abs(a)) < 0.18
                d.append(a)
            measured = (d[0] - d[1]) / 16
            expected = u.astype(float) / 108
            if record["changed"]:
                expected += (u @ fine) * fine / (432 * (fine @ fine))
            np.testing.assert_allclose(measured, expected, atol=1e-12, rtol=0)
        if not record["changed"]:
            for key, target in (("broad", 0.70934935), ("fine", 0.96267104)):
                r = record[key]
                dilution = 6 * (1 - target) / n
                assert abs(1 - r["field_gain"] - dilution) < 1e-8
                assert abs(r["screened_price"] - (1 - dilution) / 108) < 1e-10
        assert (
            abs(record["forecast"][0][0] - record["held"]["arms"][0]["profile"][0])
            < 1e-12
        )


def test_derivatives_on_whole_box():
    iv = MPIntervalContext()
    iv.dps = 35
    t = iv.mpf([-0.1, 0.1])
    r = iv.mpf([0.49, 2.05])
    g = iv.mpf([0.7853, 0.7855])
    w = iv.sqrt(g * g + t**2)
    c = iv.cos(w)
    h = iv.sin(w) / w
    q = g * h
    a = iv.sqrt(1 - q**2)
    y = (1 + a**2 - q**2 * r) / (2 * a)
    assert c > 0.7 and 0.31 < y and y < 0.91
    assert 0.4 < iv.atan2(iv.sqrt(1 - y**2), y) < 1.26
    # cos(angle) as a function of a=|b|, with q²=1-a².
    slope = abs(1 + r - (1 - r) / a**2) / (2 * iv.sqrt(1 - y**2))
    # h'(w)/w = -int_0^1 x sin(wx)/w dx. |dq/dg| <= 1.
    j = iv.mpf([-1, 0]) / 3
    arg_t = (c * (h + t**2 * j) + t**2 * h**2) / a**2
    arg_g = t * g * (c * j + h**2) / a**2
    assert abs(arg_t - 1) + slope * q / a * g * abs(t) / 3 < 0.5
    assert q**2 / (2 * a * iv.sqrt(1 - y**2)) < 0.85
    assert 1 + abs(arg_g) + slope * q / a < 8
    assert 4 * (0.85 * 64 + 8) / 3 / (1 - 1 / 3) < 125


def test_unresolved_and_stationary_mixture():
    m = DATA["mixture_control"]
    for arm in m["arms"]:
        p = np.asarray(arm["profile"])
        assert abs(arm["swap_reject"] - 0.0475) < 1e-13
        with pytest.raises(ValueError, match="orientation"):
            s.invert(p, (p[:-1] + p[1:]) / 2, DATA["exchange"])
    assert 0.0089418 < m["price"] < 0.0089419
    assert abs(108 * m["price"] - 1) > 0.034
