"""Moving apertures, coherent cost and exact interval checks at extremal tips."""

import json
from math import hypot, pi, sqrt

from flint import arb
import numpy as np
import pytest

from . import moving_pulse as p


def test_boxes_with_open_collar():
    # Signs of derivatives in moving_pulse.md reduce all four checks to corners.
    for low, start, end, limit in p.BOXES:
        l0, t0, t1, b = [arb(str(x)) for x in (low, start, end, limit)]
        d = arb("0.0001")
        b += d
        g = (1 + b * b).sqrt()

        def endpoint(r, t, sign, side):
            return (
                t.exp() * ((1 - r * r).sqrt() + side * b * r) / (2 * (1 - sign * g * r))
            )

        lo, hi = l0 - d, arb("0.5") + d
        past, future = t0 - d, t1 + d
        assert endpoint(hi, past, -1, -1) > arb(".01") + arb(".00059")
        assert endpoint(hi, future, 1, 1) < arb(".99") - arb(".00059")
        assert endpoint(lo, future, -1, 1) < arb(".4875") - arb(".015")
        assert endpoint(lo, past, 1, -1) > arb(".5125") + arb(".015")
        assert ((1 - hi * hi).sqrt() * g + b) / (1 - g * g * hi * hi).sqrt() < arb(
            "1.3"
        )
        assert future.exp() * hi / (2 * (1 - g * g * hi * hi).sqrt()) < arb(".34")
    with pytest.raises(ValueError, match="prepared region"):
        p.waist(0.0125, 0.50, 0.13, 0.01)
    with pytest.raises(ValueError, match="support"):
        p.waist(0.0125, 0.20, -0.20, 0.20)


def test_release_against_propagated_data():
    receipt = json.loads(p.OUT.read_bytes())
    fresh = p.read()
    np.testing.assert_allclose(receipt["margins"], fresh["margins"], atol=1e-14, rtol=0)
    np.testing.assert_allclose(receipt["shifted"], fresh["shifted"], atol=1e-10, rtol=0)
    for row, stored in zip(fresh["rows"], receipt["rows"], strict=True):
        assert row == pytest.approx(stored, rel=0, abs=1e-10)
        args = [row[key] for key in ("width", "r", "tau", "b")]
        values = (p.waist(*args, order=144), row["initial"], row["waist"])
        np.testing.assert_allclose(values, row["prediction"], atol=1e-10, rtol=0)


def test_independent_odd_control():
    for offset in [0.0, 0.01]:
        results = []
        for tilt in (-0.2, 0.2):
            args = p.pulse.WIDTHS[0], 0.5, 0, tilt, offset
            y = p.waist(*args)
            np.testing.assert_allclose(
                [p.initial(*args), p.forecast(*args)], y, atol=1e-10, rtol=0
            )
            results.append(y)
        if offset:
            assert results[1] - results[0] > 0.19
        else:
            assert abs(results[1] - results[0]) < 1e-11


def test_aperture_difference_holds_out_time_and_tilt():
    for width in p.pulse.WIDTHS:
        energy = p.STAR * p.pulse.energy(width)[0]
        for x, y, t, b in [
            (0.20, 0.24, 0, 0.2),
            (0.40, 0.48, 0, -0.2),
            (0.25, 0.50, 0.13, 0.005),
            (0.25, 0.375, -0.20, -0.005),
            (0.25, 0.50, 0, 0),
        ]:
            qx, qy = sqrt(1 - x * x), sqrt(1 - y * y)
            diff = y * p.waist(width, y, t, b) / (2 * qy) - x * p.waist(
                width, x, t, b
            ) / (2 * qx)
            expected = pi * energy * (1 / qy - 1 / qx)
            assert abs(diff - hypot(1, b) * expected) < 1e-11
            if b:
                assert abs(diff - expected) > 1e-5
