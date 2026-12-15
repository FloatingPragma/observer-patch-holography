"""Recover moments without the central aperture, even with endpoint offsets."""

from fractions import Fraction
from hashlib import sha256
import json
from math import pi

import numpy as np
import pytest

from . import six_marks as m

s = m.s


def test_exact_columns_and_minimum_support():
    # Five independent endpoint errors and three moments. Use rational arithmetic.
    rows = []
    for i, a in enumerate(map(Fraction, m.A)):
        for j, b in enumerate(map(Fraction, m.B)):
            rows.append(
                [-a * b / (b - a), (a + b) / (b - a), -1 / (b - a)]
                + [int(i == k) for k in range(3)]
                + [int(j == k) for k in range(2)]
            )
    table = np.array(rows, dtype=object)
    assert np.array_equal(
        m.MATRIX @ table, np.c_[np.diag([1, 1, 16]), np.zeros((3, 5))]
    )
    assert not (m.HOLD @ table).any()
    # Independent columns by the left inverse on moments and independent
    # row/column offsets. All unbiased energy rules differ by t times HOLD.
    cuts = [-Fraction(int(k), int(j)) for k, j in zip(m.MATRIX[1], m.HOLD, strict=True)]
    assert len(set(cuts)) == 9
    assert min(sum(abs(m.MATRIX[1] + t * m.HOLD)) for t in cuts) == 210


def test_independent_offsets_and_held_failure():
    x = np.array([0.41, 0.439, 0.49, 0.52, 0.538])
    d = np.array([3.0, 1.0, 1.0, 2.0, 0.7])
    y = np.array([[m.interval(a, b, x, d) for b in m.B] for a in m.A])
    y += np.outer([1.7, 0.15, -0.1], np.ones(3)) + np.array([-0.3, 0.4, 1.2])
    clean = y[1, 1]
    y[1, 1] = np.nan
    found, hold = m.infer(y)
    np.testing.assert_allclose(found, [sum(d), d @ x, d @ (x * x)], atol=1e-12, rtol=0)
    assert hold == pytest.approx(clean, abs=1e-13)
    y[0, 0] += 0.08
    altered, unseen = m.infer(y)
    assert altered[1] - found[1] == pytest.approx(0.24)
    assert unseen - clean == pytest.approx(-0.02)
    with pytest.raises(AssertionError):
        m.interval(0.42, 0.78, x, d)


def test_compare_shifted_launch_clocks():
    stored = json.loads(m.OUT.read_bytes())
    assert stored["two_endpoint_sensitivity"] == 210
    results = []
    for arm in stored["moved"]:
        y = m.from_launch(s.BASE, s.p.WIDTHS[0], arm["shift"])
        np.testing.assert_allclose(y, arm["scores_over_2pi"], rtol=0, atol=1e-10)
        (mass, energy, second), held = m.infer(y)
        assert energy / mass == pytest.approx(0.5 + arm["shift"], abs=2e-12)
        assert held == pytest.approx(y[1, 1], abs=2e-13)
        results.append((mass, energy, second - energy**2 / mass))
    np.testing.assert_allclose(
        np.divide(*reversed(results)), [1, 17 / 15, 1], atol=2e-8, rtol=0
    )


def test_predictions_before_any_exterior_measurement():
    raw = s.OUT.read_bytes()
    receipt = json.loads(m.OUT.read_bytes())
    assert receipt["sign_record_sha256"] == sha256(raw).hexdigest()
    assert (
        receipt["field_reference_sha256"]
        == sha256(m.shell.OUT.read_bytes()).hexdigest()
    )
    errors = dict.fromkeys(s.p.WIDTHS, 1e3)
    for recorded, row in zip(
        json.loads(raw)["pulses"], receipt["measured"], strict=True
    ):
        n, w = row["n"], row["width"]
        assert (n, w) == (recorded["sweeps_per_unit"], recorded["width"])
        mass = recorded["flat_cost"]
        y = np.array(row["scores_over_2pi"])
        prob = dict(agree=recorded["agreement"], blank_chance=recorded["empty"])
        t = np.arange(recorded["first_stop"], recorded["last_stop"] + 1)
        np.testing.assert_allclose(m.apertures(n, t, prob), y, atol=1e-13, rtol=0)
        est, held = m.infer(y)
        assert held == pytest.approx(row["middle_prediction"], abs=2e-12)
        np.testing.assert_allclose(est, row["moments"], atol=2e-11, rtol=0)
        assert abs(est[0] - mass) < 2e-8
        assert abs(est[1] - mass / 2) < 2e-8
        e = est[1]
        err = abs(e - s.p.energy(w)[0] / 2)
        assert err < errors[w]
        errors[w] = err
        high = dict(prob, agree=np.array(recorded["agreement"]) + 1e-8)
        moved = m.infer(m.apertures(n, t, high))[0][1]
        assert moved - e == pytest.approx(
            row["cost_per_absolute_agreement_error"] * 1e-8, rel=2e-7
        )
        y1, y2, y3 = row["entropy_predictions"]
        for i, r in enumerate(m.shell.RIMS):
            assert row["entropy_predictions"][i] == pytest.approx(m.prediction(r, est))
        u, v, z = m.shell.RIMS
        assert m.shell.weight(u, z, y1, y3) == pytest.approx(e)
        assert m.shell.weight(u, v, y1, y2) == pytest.approx(e)
        targets = row["conditional_exterior_times_eta"]
        for k, value in m.exterior(e).items():
            assert targets[k] == pytest.approx(value, abs=2e-10)
        assert targets["volume"] == pytest.approx(pi * e * m.shell.shell(u, z))
        np.testing.assert_allclose(
            np.array(m.shell.RIMS) ** 2 * targets["inward"], e / 4
        )
        assert row["eta_times_strength"] == pytest.approx(e / 4)
        assert targets["interval_ratio"][0] < 0 < targets["interval_ratio"][1]
        assert targets["bend"] * 4 / e == pytest.approx(0.39763057, abs=1e-8)
        assert targets["proper_excess"] * 4 / e == pytest.approx(0.03749087, abs=1e-8)
    assert max(errors.values()) < 0.029
