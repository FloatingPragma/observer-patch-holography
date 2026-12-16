"""Conditional inference and discriminating examples for the screened stock."""

import json
from fractions import Fraction as F
from math import log

import pytest

from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.area import (
    stock,
)


def test_extraction_and_receipt():
    out = stock.result()
    assert json.loads(json.dumps(out, default=str)) == json.loads(
        (stock.HERE / "stock.json").read_text()
    )
    rows = out["recorded"]
    assert [r["incoming_Y"] for r in rows] == [1, 1, 1, 2, 2]
    assert [r["grant"] for r in rows] == [True] * 4 + [False]
    assert out["sharp_columns_checked"] == 175


def test_granted_inversion_across_closed_simplex():
    for x in range(15):
        for z in range(15 - x):
            p = (F(x, 14), F(14 - x - z, 14), F(z, 14))
            den = 56 - x - z
            q = stock.invert(F(x, den), F(z, den))
            assert q["p"] == p
            assert q["a"] == F(den, 56)
            assert q["mean_YZ"] == F(3 * (x - z), 56)
            assert q["W"] == F(x + z, 112)
    with pytest.raises(ValueError, match="admissible"):
        stock.invert(F(17, 50), F(0))


def test_opposite_signed_sources_have_equal_cost_and_capacity():
    a = stock.invert(F(3, 52), F(1, 52))
    b = stock.invert(F(1, 52), F(3, 52))
    assert a["a"] == b["a"] == F(13, 14)
    assert a["W"] == b["W"] == F(1, 28)
    assert a["mean_YZ"] == -b["mean_YZ"] == F(3, 28)


def test_first_and_second_biased_coins_with_same_erasure_probability():
    # A nonsingle source. Keep the total chance of loss 1/4, but allow the
    # first transfer on 1/3 and the conditional second on 3/4 of their trials.
    c = {(1, True): F(2, 3), (0, True): F(1, 12), (2, True): F(0), (0, False): F(1, 4)}
    with pytest.raises(ValueError, match="grant prediction"):
        stock.infer(c)


def test_native_entropy_slopes():
    def measured(t):
        x = F(1, 7) + t
        z = F(1, 7) + 3 * t
        return stock.entropy([x, 1 - x - z, z]), stock.entropy(
            [1 - (x + z) / 2, x / 4, x / 4, z / 4, z / 4]
        )

    h = F(1, 1000000)
    dz, dx = [
        (r - l) / float(h) for l, r in zip(measured(-h), measured(h), strict=True)
    ]
    assert dz == pytest.approx(8 * log(5), abs=2e-9)
    assert dx == pytest.approx(4 * log(24), abs=2e-9)
    assert dz - dx == pytest.approx(4 * log(25 / 24), abs=3e-9)


def test_mislabeled_double_preserves_odd_decision_but_breaks_reciprocity():
    owners = stock.records.read()
    route = stock.records.ROUTES[3]
    x, _, y = route[:3]
    gate = owners[x]["neighbors.u32"].index(y)
    owners[x]["rows.u8"][4 + gate] ^= 8
    with pytest.raises(ValueError, match="reciprocal load pair"):
        stock.observed(owners, route)
