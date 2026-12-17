"""Exact finite inequalities, independent metric simulations and source checks."""

import json
from math import isclose, tanh

import numpy as np
import pytest
import sympy as s

from ..matter import test_vacuum as vacuum
from . import finite as f
from . import record as r


def test_twenty_directions_no_area():
    stack = s.Matrix.vstack(*(vacuum.clocks(i) for i in vacuum.FIVE))
    mat = vacuum.BIANCHI.col_join(stack)
    assert mat[:25, :].rank() == 19
    slots = (0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 14, 16, 17, 18, 19, 21, 24, 25)
    rows = mat[[0, *(i + 1 for i in slots)], :]
    inv = rows.inv()
    assert inv * rows == s.eye(21)
    assert max(sum(abs(x) for x in row[1:]) for row in inv.tolist()) == s.Rational(
        9532513, 281520
    )


def test_negative_positive_and_adverse():
    book = f.report()
    for name, k in zip(("negative", "flat", "positive"), (-1, 0, 1), strict=True):
        case = book[name]
        assert case["inside"] and case["curvature"][0] < k < case["curvature"][1]
        assert case["speed"][0] < 0.5 < case["speed"][1]
        for send in f.SEND:
            assert abs(f.free_static(k, 0.5, send) - f.exact(k, 0.5, send)) < 2e-11
    for name in ("quartic", "constant_wait", "constant_acceleration"):
        assert not book[name]["inside"]
    for name in ("mimic_motion", "mimic_wait"):
        assert book[name]["inside"]
        assert abs(book[name]["held"] - book["positive"]["held"]) < 2 * f.TICK
    for name in ("product_first", "product_second", "isotropic_same_mean"):
        assert book[name]["inside"]
    assert (
        book["product_first"]["curvature"][0]
        > 1
        > book["isotropic_same_mean"]["curvature"][1]
    )
    assert (
        book["product_second"]["curvature"][1]
        < 0.1
        < book["isotropic_same_mean"]["curvature"][0]
    )
    # The forecast is independent of the withheld return even after tampering.
    pairs = book["positive"]["pairs_in_ticks"]
    pairs[2][1] += 2000
    assert pairs[2][1] * f.TICK > f.predict(f.estimate(pairs[:2]), pairs[2][0])[1]


def test_ordinal_relaunch():
    for k in (-1, 0, 1):
        data = f.relaunch(k)
        assert f.ordinal(data) == k
        if k:
            # Send and return order under arbitrary monotone clock deformation.
            for chain in data["chains"]:
                for row in chain:
                    row[1], row[2] = row[1] ** 3, row[2] ** 3
            data["origin"] = data["origin"] ** 3
            assert f.ordinal(data, error=0) == k
    data = f.relaunch(1)
    with pytest.raises(ValueError):
        f.ordinal(data, error=5)
    for speed in (0.2, 0.5, 0.65):
        for send in (0.025, 0.05, 0.075):
            reply = f.exact(1, speed, send)
            assert isclose(
                tanh(reply / 2) / tanh(send / 2),
                (1 + speed) / (1 - speed),
                rel_tol=1e-10,
            )


def test_local_brackets():
    x, y = s.symbols("x y")
    p = 1 + 2 * x**2 + 2 * x**4
    u = p * s.diff(p, x) / 2
    g = u
    for _ in range(3):
        g = s.expand(p * y * s.diff(g, x) + u * s.diff(g, y))
    assert g.subs({x: s.Rational(1, 10), y: 1}) < 85
    for k in (-1, 0, 1):
        for b in (0, 2):
            tick = 2**-35
            tape = [
                [round(j / tick), round(f.free_static(k, 0.5, j, b) / tick)]
                for j in (0.003, 0.006, 0.009)
            ]
            bracket = r.estimate(tape, tick, 100)
            assert bracket[0] < -k < bracket[1] and bracket[1] - bracket[0] < 0.066
    uncertain = r.estimate(tape, 2**-35, 10000)
    assert uncertain[0] < 0 < uncertain[1]


def test_paired_forecast():
    receipt = json.loads((r.HERE / "receipt.json").read_text())
    book = receipt["geometry_control_only"]
    n = r.reversal.normals()
    odd = r.X * (n @ r.P) ** 2
    for arm, sign in (("positive", 1), ("negative", -1)):
        raw = book["synthetic_pairs"][arm]
        np.testing.assert_allclose(r.recover(raw), -3 + sign * odd, atol=6e-6, rtol=0)
    assert abs(book["odd_prediction"] - book["odd_observed"]) < 1e-6
    assert abs(book["potential_prediction"] - 3) < 6e-6 and abs(book["force"]) < 2e-6
    forecast = r.forecast()
    assert forecast == receipt["signed_mean_cubic_forecast_and_halfwidth"]
    value, width = np.array(forecast["ray"]).T
    assert np.all(np.abs(value + 0.5 * 0.75 * odd / 18) < width)
    assert forecast["mixture"][0][0] + forecast["mixture"][0][1] < value[0] - width[0]
    assert forecast["shuffle"][0][0] > 0


def test_metric_integration_off_pole_changes():
    n = r.reversal.normals()[7]
    runs = [r.laboratory(n, r.X, c, 0.003) for c in (0, 0.1)]
    assert runs[0] != runs[1]
    for run in runs:
        assert abs(r.recover([run])[0] + 3 - r.X * (n @ r.P) ** 2) < 3e-5


def test_clock_sweep_and_direction():
    # Differentiate a free return after a general smooth clock change by
    # formal composition at the launch. b and c are clock derivatives.
    m, a, b, c, k = s.symbols("m a b c k")
    assert (
        s.simplify(
            (m**2 - 1) / 12 - ((m - 1) / (m + 1)) / (3 * (1 - (m - 1) / (m + 1)) ** 2)
        )
        == 0
    )
    d2 = (m * b - b * m**2) / a
    d3 = (m * c - k * m * (m**2 - 1) * a**3 / 2 - c * m**3 - 3 * b * m * d2) / a
    rate = -d2 / (m * (m - 1))
    schwarz = d3 / m - 3 * (d2 / m) ** 2 / 2
    inferred = -2 * (schwarz / (m**2 - 1) + c / a - 3 * rate**2 / 2)
    assert s.simplify(rate - b / a) == s.simplify(inferred - k * a**2) == 0
    # Return slopes give the Lorentz Gram matrix of the co-launched mirrors.
    n = r.reversal.normals()
    gram = -n @ r.ETA @ n.T
    slopes = (gram + np.sqrt(np.maximum(0, gram**2 - 1))) ** 2
    recovered = 0.5 * (np.sqrt(slopes) + 1 / np.sqrt(slopes))
    np.testing.assert_allclose(recovered, gram, atol=1e-13)
    assert np.linalg.matrix_rank(recovered) == 4
    assert np.linalg.matrix_rank(recovered[:4, :4]) < 4
    assert np.linalg.matrix_rank(recovered[np.ix_([0, 1, 3, 5], [0, 1, 3, 5])]) == 4


def test_action_balance_keeps_trace_change():
    # A pure change in sectional curvature reverses the sign between these
    # two normal contractions. Add a null part to distinguish a scalar fit.
    normals = r.reversal.normals()
    null = (normals @ r.P) ** 2
    drive = 0.07
    shift = 0.11

    def ricci(sign):
        return -3 * (1 + sign * shift) + sign * drive * null

    half = (ricci(1) - ricci(-1)) / 2
    response = half + (r.reversal.trace7(ricci(1)) - r.reversal.trace7(ricci(-1))) / 4
    np.testing.assert_allclose(response, 3 * shift + drive * null, rtol=0, atol=1e-13)
    assert half.max() < 0 < response.min()
