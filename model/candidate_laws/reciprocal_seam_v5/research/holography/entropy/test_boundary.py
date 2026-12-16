"""Discriminating checks on the sign, support, eligibility and inference."""

import json
from fractions import Fraction as F

import pytest

from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy import (
    boundary as b,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy import (
    records,
)


def test_five_deposited_pairs_and_all_branches():
    v = b.result()
    assert v["column_checks_per_order"] == 175
    assert v["inventory_checks"] == 30
    assert json.loads(json.dumps(v, default=str)) == json.loads(
        (b.HERE / "balance.json").read_text()
    )
    assert [(q["j_YZ"], q["grant"]) for q in v["recorded"]] == [
        (0, True),
        (0, True),
        (0, True),
        (-3, True),
        (-3, False),
    ]


def test_measured_zero_differs_from_an_erasure():
    v = records.read()
    x, receiver, *_ = case = records.ROUTES[1]
    data = b.route(v, case)
    assert data["receiver_delta"] == 0 and data["grant"]
    slot = v[receiver]["neighbors.u32"].index(x)
    v[receiver]["electric.i8"][7] = -128
    with pytest.raises(ValueError, match="receiver booking"):
        b.route(v, case)
    v[receiver]["electric.i8"][7] = slot
    v[receiver]["rows.u8"][37 + slot] = 255
    with pytest.raises(ValueError, match="receiver signal"):
        b.route(v, case)


def test_reversed_order_same_work_wrong_capacity():
    for stock in (0, 6):
        for message in (4, 5):
            observed, changed = (
                b.column(0, 6, stock, message, 4, rev) for rev in (False, True)
            )
            assert observed["source"] == changed["source"] == F(1, 8)
            assert observed["grant"] == F(3, 4)
            assert changed["grant"] == 1
            assert observed["charged_and_lost"] == F(1, 8)


def test_null_signed_signal_and_null_price():
    d = b.mixtures()
    lo, hi = d["symmetric-"], d["symmetric+"]
    assert lo["mean_YZ"] == hi["mean_YZ"] == 0
    assert hi["W"] - lo["W"] == F(1, 28)
    assert hi["A"] - lo["A"] == -F(1, 14)
    lo, hi = d["imbalance-"], d["imbalance+"]
    assert lo["A"] == hi["A"] == F(13, 14)
    assert lo["W"] == hi["W"] == F(1, 28)
    assert lo["weak_next"] == hi["weak_next"]
    assert lo["colour_next"] != hi["colour_next"]
    assert lo["mean_YZ"] == -hi["mean_YZ"] != 0


def test_measured_gate_can_be_blind_to_a_message():
    # Two colour labels have the same charge, hence every received symbol coincides.
    for z in range(7):
        assert b.column(0, 6, z, 1, 4) == b.column(0, 6, z, 2, 4)
    assert b.Q[1] == b.Q[2] and b.Q[4] != b.Q[5]
