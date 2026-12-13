"""Blind dwell readout, amplitude controls and the exact price ambiguity."""

import json
from math import cos, hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import split_clock as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_held_out_histories():
    check(m.read(), DATA)
    for field in DATA["fields"]:
        for k, case in field["cases"].items():
            fit = case["fit"]
            if k == "copied":
                assert fit is None
                assert (
                    max(abs(m.rate(v)) for bank in case["counts"] for v in bank) < m.EPS
                )
                continue
            rate = {"parked": 0, "positive": 1 / 36, "negative": -1 / 36}[k]
            assert abs(fit["radians"] - rate) <= fit["error"] < 0.000725
            for (lo, hi), bank in zip(
                fit["predicted_third"], case["counts"][2], strict=True
            ):
                assert lo < m.rate(bank) - m.EPS < m.rate(bank) + m.EPS < hi
        plus, minus = [
            field["cases"][k]["fit"]["predicted_third"][1]
            for k in ("positive", "negative")
        ]
        assert plus[0] > minus[1] + 0.06


def test_two_quadratures_and_recording_control():
    for f in (-3, -1, 0, 70):
        g = pi / 4
        w = hypot(g, (2 * f + 3) / 72)
        sector, _ = m.source.prepare(DATA["owners"], f)
        for k in (0, 1, 2, 7):
            a = 1 - 2 * (g * sin(k * w) / w) ** 2
            b = g * sin(2 * k * w) / w
            for theta in (-1.2, 0, 0.21, pi / 2):
                p = m.joint(sector, 1, k, collar=theta)
                assert abs(m.score(p) - (a * cos(theta) + b * sin(theta)) / 2) < 1e-13
                assert abs(p[:, :, 0].sum() - 0.25) < 1e-13
                assert (
                    abs(m.score(m.joint(sector, 1, k, collar=theta, copy=True))) < 1e-13
                )
            if f == 70 and k == 1:
                assert b < 0


def test_all_bins_and_all_counts():
    s, _ = m.source.prepare(DATA["owners"], 0)
    for n in (1, 7):
        a = m.joint(s, n, 3, rates=(0.25, 0.1))
        for opts in (dict(collar=0.4), dict(rates=(1.25, 2.1))):
            np.testing.assert_allclose(a, m.joint(s, n, 3, **opts), atol=1e-13, rtol=0)
    with pytest.raises(ValueError):
        m.rate([0, 1, 0])
    assert len(list(m.book.columns())) == 104
    assert len(m.book.echo().todok()) == 142
