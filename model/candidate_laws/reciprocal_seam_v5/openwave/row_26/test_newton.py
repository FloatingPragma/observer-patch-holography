"""Compare the two dynamics implementations and check the source obstruction."""

import json
from math import pi

import numpy as np
import pytest

from ...research.holography.common.settled.echoport import echo
from . import newton as n


def test_snapshot():
    saved = json.loads((n.HERE / "result.json").read_text())
    calc = n.run()
    saved_rows = saved.pop("records")
    rows = calc.pop("records")
    assert saved.keys() == calc.keys()
    for key, value in saved.items():
        if isinstance(value, float):
            assert calc[key] == pytest.approx(value, abs=1e-12)
        else:
            assert value == calc[key]
    for row, record in zip(rows, saved_rows, strict=True):
        assert row.keys() == record.keys()
        for k, v in record.items():
            if k == "word":
                assert row[k] == v
            else:
                np.testing.assert_allclose(row[k], v, atol=1e-12, rtol=0)


def test_chord():
    # Any fixed affine blank and slope give zero. The quadratic plant does not.
    def values(q):
        return q, 1.5 + q / 4, q * q

    linear, curved = n.contrast([values(q) for q in (0.75, 0.5, 0.25)])
    assert linear == 0 and curved == 1 / 16
    with pytest.raises(AssertionError):
        n.contrast([values(q) for q in (0.5, 0.5, 0.25)])


def test_recorded_operator():
    for word in ("0101001", "01", "0001011"):
        _, p, inside, marked = echo.trial(word)
        np.testing.assert_allclose(
            n.echo_check(word, pi / 4)[:, 2:4], p[:2], rtol=0, atol=1e-13
        )
        np.testing.assert_allclose(
            n.echo_check(word, pi / 4, True)[:, :2], inside[:2], rtol=0, atol=1e-13
        )
        assert abs(p[0, 0] - marked[0, 0]) > 0.1


def test_best_affine_error():
    t = n.run()
    for vacuum in (0, 1, 2):
        q, a, v = np.array(
            [
                [r["q"], r["mu_zero_background"], r["background_multiplier"]]
                for r in t["records"]
            ]
        ).T
        m = a - vacuum * v
        slope = (m[0] - m[2]) / (q[0] - q[2])
        floor = (t["chord_residual_mu"] - vacuum * t["chord_residual_background"]) / 2
        best = m[0] + slope * (q - q[0]) - floor
        np.testing.assert_allclose(m - best, [floor, -floor, floor], rtol=0, atol=1e-13)
