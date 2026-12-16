"""Check the signed field transfer, the held material answer and the blind rows."""

from collections import Counter
from fractions import Fraction as F
import json

import numpy as np

from ..row_26 import return_work as rw
from . import integer_probe as probe


def test_darts_and_response():
    chart, (bc, _, _), _ = probe.pg.survey()
    rows = list(chart.series(bc, 2))
    for d, expected in zip(
        probe.DARTS,
        [(0, F(1, 18), F(17, 162)), (0, 0, F(1, 54))],
        strict=True,
    ):
        i = chart.face(*d)
        assert [row.get(i, 0) for row in rows] == list(expected)
        boundary = chart.boundary[i]
        assert Counter(x for x, _ in boundary) == Counter(y for _, y in boundary)
    curl, area, transfer = rw.geometry()
    # Independent ten-link transfer on all currents, before any integer restriction.
    response = -(curl[:, 2] * (2 // area)) @ curl
    assert np.array_equal(81 * response, 21 * transfer[3] - 18 * transfer[4])
    cases = Counter()
    for _, jumps in rw.launches():
        raw = int(response @ jumps)
        if raw % 18 == 0:
            price = int(np.sum((2 // area) * (curl @ jumps) ** 2))
            cases[raw // 18, price] += 1
    assert cases == {(0, 0): 4, (0, 64): 4, (1, 148): 4}


def test_signed_held_comparison():
    result = probe.report()
    saved = json.loads(probe.OUT.read_text())
    assert result["darts"] == saved["darts"] and result["columns"] == saved["columns"]
    assert result["rows"].keys() == saved["rows"].keys()
    rates = {}
    for name, cost in zip(
        probe.MASKS, ["0", "58/729", "101/972", "389/3888"], strict=True
    ):
        row = result["rows"][name]
        stored = saved["rows"][name]
        k = int("CD" in name)
        p, odd, held = rates[name] = row.pop("rates")
        np.testing.assert_allclose(rates[name], stored.pop("rates"), rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            [row.pop("inferred_shift"), stored.pop("inferred_shift")],
            k,
            rtol=0,
            atol=1e-12,
        )
        assert row == stored
        assert row["BC"] == ["0", "0", str(k)]
        assert row["work"] == cost and row["predicted_shift"] == str(k)
        expected = probe.pg.contact(k)
        np.testing.assert_allclose(
            [p, odd, held],
            [expected["hop"], expected["odd"], probe.bg.forecast(p, odd)],
            rtol=0,
            atol=1e-12,
        )
    assert rates["empty"][2] - rates["CD AJ BK"][2] > 0.00498
    eps = 1e-4
    err = 1.09 * eps / (0.49 - eps)
    assert 4 * err / (0.03536 - 2 * err) < 0.026
