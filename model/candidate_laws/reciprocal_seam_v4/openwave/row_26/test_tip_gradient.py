"""Exact null space and recovery on quadratic lapse slopes."""

import json

import numpy as np
import pytest
import sympy as sp

from . import tip_gradient as t

r = t.r


def row(x):
    a, b, c = x
    return [a, b, c, a * a, a * b, a * c, b * b, b * c, c * c]


def test_all_enrolled_tips_and_midpoint():
    pin, positions, links = t.chart()
    assert pin == json.loads(r.OUT.read_text())["manifest"]
    assert len(positions) == 34 and links == 41
    for k, (owner, _) in r.sr.points().items():
        np.testing.assert_array_equal(positions[owner], r.POINTS[k])
    matrix = sp.Matrix([row(list(map(int, x))) for x in positions.values()])
    null = sp.Matrix([1, 1, 1, 1, 2, 2, 1, 2, 1])
    assert matrix.rank() == 8 and matrix * null == sp.zeros(34, 1)
    mid = sp.Matrix([row([0, -sp.Rational(1, 2), 0])])
    assert (mid * null)[0] == -sp.Rational(1, 4)
    assert matrix.col_join(mid).rank() == 9


def test_two_exact_decoders():
    s = sp.sqrt(5)
    target = sp.Matrix(
        [
            0,
            0,
            0,
            5 + s,
            (5 + 3 * s) / 2,
            (5 + 3 * s) / 2,
            5 + s,
            (5 + 3 * s) / 2,
            5 + s,
        ]
    )

    def tips(keys):
        return sp.Matrix([row(list(map(int, r.POINTS[k]))) for k in keys])

    mu = sp.Matrix([-(5 + 3 * s) / 2, -(45 + 19 * s) / 2, -5 - s])
    station = tips("156X")
    correction = mu.col_join(sp.zeros(6, 1))
    weights, _ = station.T.gauss_jordan_solve(target + correction)
    np.testing.assert_allclose(np.array(weights, float).ravel(), r.TIPS)
    np.testing.assert_allclose(np.array(mu, float).ravel(), t.MU)
    assert t.DIRECTION @ r.G @ t.DIRECTION == pytest.approx(1)
    radial = 2 * tips("1") - 4 * sp.Matrix([row((0, -sp.Rational(1, 2), 0))])
    matrix = tips("13456XYW").col_join(radial)
    weights, _ = matrix.T.gauss_jordan_solve(target)
    np.testing.assert_allclose(np.array(weights, float).ravel(), r.ONE)


def test_readouts_and_wrong_midpoint():
    out = t.report()
    saved = json.loads(t.OUT.read_text())
    for key in ("manifest", "enrolled_links", "layers", "independent_clock_record"):
        assert out[key] == saved[key]
    assert out["layers"] == {"-1": 17, "0": 17}
    for key in ("mu", "norm", "unit_direction"):
        np.testing.assert_allclose(out[key], saved[key], rtol=1e-13)
    for key, radar in r.cases().items():
        arm = out["supplied_controls"][key]
        expected = saved["supplied_controls"][key]
        for k, x in arm.items():
            assert x == pytest.approx(expected[k], rel=1e-12, abs=1e-11)
        for k in ("midpoint", "gradient"):
            assert arm["laplacian"][k] == pytest.approx(radar["lap"], abs=1e-11)
            assert arm["area"][k] == pytest.approx(radar["area"], abs=1e-11)
    hidden = out["supplied_controls"]["hidden"]
    assert hidden["area"]["gradient"] > 95
    assert abs(hidden["area"]["endpoint_average"]) < 1e-10
    assert out["supplied_controls"]["de_sitter"]["area"]["endpoint_average"] > 45
