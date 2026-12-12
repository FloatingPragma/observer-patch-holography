"""Check the gap, transfer rule and the response of an unforced hand."""

import json
import numpy as np
from fractions import Fraction as Q

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.local_response.response import (
    HERE,
    ORDERS,
    DIVISIONS,
    bounds,
    cost,
    weights,
)

BOOK = json.loads((HERE / "readings.json").read_text())


def test_known_modes_without_field_solver():
    lam = np.array([0.01, 0.01698, 0.04, 0.5, 1.0, 8.999, 9.0])
    angle = np.arccos(1 - lam / 18)
    t = np.arange(2 * ORDERS + 1)[:, None]
    samples = np.cos((t + 0.5) * angle) / np.cos(angle / 2)
    seen = cost(np.rint(samples * DIVISIONS))
    expected = 1 / np.sqrt(lam * (1 - lam / 36))
    assert max(abs(seen - expected)) < bounds()["two_link_counter_error"] / 2
    np.testing.assert_allclose(
        cost(np.rint(samples * DIVISIONS) + 10**10), seen, atol=1e-14, rtol=0
    )
    assert np.sum(abs(weights())) < 400 / 3


def test_verified_spectral_floor():
    record = BOOK["certificate"]
    assert record["negative_pivots"] == 1 and Q(record["floor"]) == Q(1, 100)
    assert Q(record["residual_infinity"]) * Q(record["inverse_infinity_bound"]) < 1
    assert BOOK["counter_rows"] == 2 * ORDERS + 1
    assert BOOK["examples"]["0"] == [DIVISIONS] * 6 + [0] * 6


def test_no_cross_comparison():
    for q, t in BOOK["tags"].items():
        assert abs(t["inward"] - t["held"]) < 1e-10
        if q == "0":
            assert t["held"] == t["inward"] == 0
        else:
            assert 0.25 < 1 - t["ignoring_cross"] / t["inward"] < 0.28
