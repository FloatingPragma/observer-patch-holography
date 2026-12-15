"""The conditional kernel, finite one-copy controls and a precision check."""

from itertools import product
import json

import numpy as np

from . import field_contrast as c

DATA = json.loads(c.OUT.read_bytes())


def test_record_and_controls():
    fresh = c.report()
    assert fresh == DATA
    for case in fresh["fields"].values():
        assert case["independent_field"] is None
        for panel in case["controls"].values():
            a = np.array(panel["values"])
            plus, minus = a.T
            delta = plus - minus
            assert abs(delta[0]) > 0.0096
            np.testing.assert_allclose(
                delta, delta[0] * np.array([1, 0.5, 0.25]), atol=3e-10
            )
            assert abs(panel["comparison"]["held_odd_miss"]) > 0.0072
            assert panel["comparison"]["inferred_slope"] is None
            # A positive affine acceptance on the entire segment.
            for h in np.linspace(-4.9, 4.9, 11):
                conditional = a / (1 + h * np.outer(c.STEPS, [1, -1]))
                d = conditional[:, 0] - conditional[:, 1]
                assert abs(d[1]) <= abs(d[0]) / 2 + 1e-9


def test_gain_angular_and_background():
    ten = json.loads(c.t.OUT.read_bytes())
    for name, panel in DATA["fields"].items():
        for kind, forecast in panel["forecasts"].items():
            rows = np.array(forecast["values"])
            if kind == "recurring":
                np.testing.assert_allclose(
                    rows[0], ten["fields"][name]["readings"][5], atol=1e-7, rtol=0
                )
            p = c.t.ap.fe.price(forecast["sharp"])
            h = c.t.ap.price_coordinates(p)
            x = c.t.ANCHOR
            for s, pair in zip(c.STEPS, rows, strict=True):
                for sign, response in zip([1, -1], pair, strict=True):
                    y = x + sign * s * c.DIRECTION
                    v = c.t.ap.field_pair(x, y, h @ x, h @ y)
                    assert abs(response - v) < 3e-8
            fit = c.compare(3.1 * rows + 7.5)
            assert abs(fit["inferred_slope"] - forecast["slope"]) < 1e-8
            extra = (
                sum(3.1 * rows[0] + 7.5)
                + 21 * fit["even_difference"]
                + 8 * fit["odd_first"]
            ) / 2
            assert abs(extra - (3.1 * forecast["extra_positive"] + 7.5)) < 1e-7
            for key in ("odd_miss", "held_odd_miss", "held_even_miss"):
                assert abs(fit[key]) < 1e-8
            nonlin = c.compare(rows * (1 + c.STEPS[:, None] ** 2 / 4))
            assert abs(nonlin["held_even_miss"]) < 1e-8
            assert abs(nonlin["held_odd_miss"]) > 0.0076


def test_resolution():
    intervals = []
    for case in DATA["fields"].values():
        panel = case["forecasts"]["recurring"]
        t = panel["slope"]
        pad = case["recurring_allowance"]
        for signs in product([-1, 1], repeat=3):
            launch = c.forecast(np.array(panel["sharp"]) + c.SHARP * np.array(signs))
            for noise in product([-1, 1], repeat=4):
                y = np.array(launch["values"])
                y[:2] += np.array(noise).reshape(2, 2) * c.RATE
                assert abs(c.compare(y)["inferred_slope"] - t) < pad
        intervals.append((t - pad, t + pad))
    assert intervals[0][0] - intervals[1][1] > 0.0031
