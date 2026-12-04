"""Mutation controls on source visibility, transfer custody and the remote relay."""

import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.native import RECEIPT, SURVEY
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.source_decoder import (
    OUTPUT,
    outside_readout,
)


@pytest.fixture()
def readings():
    return json.loads(RECEIPT.read_bytes()), json.loads(SURVEY.read_bytes())


def test_each_single_head_identifies_the_relayed_preparation(readings):
    result = outside_readout(*readings)
    assert result == json.loads(OUTPUT.read_bytes())
    assert result["held_minus_ordinary_covariance"] == "1/88"


def test_rejects_an_extra_passive_source_read(readings):
    native, survey = readings
    native["backgrounds"]["-1,0"][3][0] = "17"
    with pytest.raises(ValueError, match="another source component"):
        outside_readout(native, survey)


def test_refuses_a_relay_that_reports_the_opposite_birth(readings):
    native, survey = readings
    panel = native["broadcast_with_marks"]
    panel["1,0"] = panel["-1,0"]
    with pytest.raises(ValueError, match="Wrong primary or auxiliary signal"):
        outside_readout(native, survey)
