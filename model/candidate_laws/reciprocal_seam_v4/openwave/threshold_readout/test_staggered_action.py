"""A source realization, an observable order bound and a one-beat exclusion."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from . import staggered_action as t
from .test_causal_action import BASE, bounded_inverse

DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_stationary_prediction_and_cancelled_line():
    t.verify(t.read(), DATA)
    assert DATA["holders"][1:4] == [1557806144, 1557804672, 1557804864]
    for i, first in enumerate(DATA["start"]):
        assert t.action.cal.clock(first)[i] == t.H[i]
    for name, expected in [("N", -1.648551), ("P", 1.409975)]:
        block = DATA[name]
        assert block["modes"] == 1259
        assert block["folded_chord"] >= 360 and block["minimum_visible"] > 2300000
        w = np.array(block["weights"]) / DATA["unit"]
        assert sum(abs(w)) < 4
        delta = block["beat_angle"] / DATA["unit"]
        assert abs(w[1] + 2 * np.cos(delta)) < 5.1e-10
        assert np.cos(delta) > 0.61
        assert (0.00023 * 2 + 5.1e-10) * 40.5 < 0.01864
        assert max(abs(np.array(block["measured_beat_only"]))) < 100
        assert block["oscillator_invariant"] > 0
        a, b = np.array(block["flux"]).T / DATA["mean_unit"]
        observed = (a - b) * DATA["phase_denominator"] / 2
        pred = np.array(block["prediction"]) / DATA["unit"]
        np.testing.assert_allclose(observed, pred, atol=1e-7, rtol=0)
        assert abs(observed[block["cut"]] - expected) < 1e-6
        assert 4.5 * (9 * 4) ** 3 * t.EPS**2 / 6 < 0.000004


def test_signed_sweep_and_positive_index_action():
    # One fast oscillator and one slow, on opposite-parity ports.
    om = np.array([2.4, 0.6])
    h = np.array([[1.0, 1.0], [1.0, -1.0]] + [[0.0, 0.0]] * 6)
    drive = np.zeros((3, 8))
    drive[0, 1] = drive[1, 0] = drive[2, 1] = 1
    x, conserved = t.predict(om, h, drive)
    assert conserved > 0 and (h @ h.T)[0, 1] == 0
    expected = np.zeros(8)
    for j, row in enumerate(drive):
        lag = 2 * t.STOP + t.H - j
        kernel = np.sin(lag[:, None] * om) / np.sin(om)
        expected += (h * kernel) @ (h.T @ row)
    np.testing.assert_allclose(x, expected, atol=1e-12, rtol=0)
    # In the slower sampling the fast mode contributes negative weight.
    assert np.sin(2 * om[0]) < 0 < np.sin(2 * om[1])


def positive(a):
    """Positive pivots by exact fraction-free elimination."""
    den = 1
    while len(a):
        pivot = a[0, 0]
        assert pivot > 0
        rest = pivot * a[1:, 1:] - a[1:, :1] * a[:1, 1:]
        assert np.all(rest % den == 0)
        a = rest // den
        den = pivot


def test_past_to_later_reports_needs_24_real_dimensions():
    for name, floor in [("N", 6000000), ("P", 2000000)]:
        b = t.field.align(BASE[name]["response"])
        # Sources at 0,-1,...,-5 and outputs 1,...,6. Lag one is zero.
        table = np.block(
            [
                [
                    (b[i + j - 1] if i + j else np.zeros_like(b[0]))[
                        i % 2 :: 2, (1 + j) % 2 :: 2
                    ]
                    for j in range(6)
                ]
                for i in range(6)
            ]
        ).astype(object)
        assert table.shape == (24, 24)
        positive(table.T @ table - floor**2 * np.eye(24, dtype=object))
        assert Q(floor, t.s.UNIT) > 24 * t.field.SLOPE_ERR


def test_one_undamped_frequency_after_prompt_terms():
    for name, bounds in [
        ("N", [(1, -447, -260), (3, 214, 514)]),
        ("P", [(1, -981, -617), (0, -339, -62)]),
    ]:
        b = t.field.align(BASE[name]["response"])
        v, r = bounded_inverse(b.astype(object) * Q(1, t.s.UNIT))
        assert bounds[0][2] < bounds[1][1]
        for i, lo, hi in bounds:
            a, b0, c = v[5:10:2, i, i + 1]
            x, y, z = r[5:10:2, i, i + 1]
            assert abs(b0) > y
            for sign in (-1, 1):
                for direction in (-1, 1):
                    cos = (a + c + sign * (x + z)) / (2 * (b0 + direction * y))
                    assert Q(lo, 1000) < cos < Q(hi, 1000)
