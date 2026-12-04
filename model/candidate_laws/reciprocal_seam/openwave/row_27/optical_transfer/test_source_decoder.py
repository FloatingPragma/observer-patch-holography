"""Mutation controls on source visibility, transfer custody and the remote relay."""

import json
from fractions import Fraction as Q
from hashlib import sha256

import pytest

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.native import RECEIPT, SURVEY
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.source_decoder import (
    OUTPUT,
    outside_readout,
    run,
)


@pytest.fixture()
def readings():
    return json.loads(RECEIPT.read_bytes()), json.loads(SURVEY.read_bytes())


def test_each_single_head_identifies_the_relayed_preparation():
    result = run()
    assert matches(OUTPUT, result)
    assert result["held_minus_ordinary_covariance"] == "1/88"
    for key, path in (("native_sha256_lf", RECEIPT), ("survey_sha256_lf", SURVEY)):
        assert result[key] == sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    laws = result["reconstructed_joint_probabilities_by_current_pair"]
    variation = sum(abs(Q(p) - Q(laws["ordinary"][key])) for key, p in laws["held"].items()) / 2
    assert variation == Q(1, 176)


def test_rejects_a_native_acquisition_from_a_different_survey(tmp_path, readings):
    native, _ = readings
    native["survey_sha256_lf"] = "0" * 64
    path = tmp_path / "native.json"
    path.write_text(json.dumps(native), encoding="utf-8")
    with pytest.raises(ValueError, match="different survey"):
        run(path, SURVEY)


def test_changed_left_variance_fails_even_with_unchanged_covariance(readings):
    native, survey = readings
    counts = native["source_counts"]["equal"]
    counts["-1,0"] += 36
    counts["1,0"] += 36
    counts["0,0"] -= 72
    with pytest.raises(ValueError, match="within-collar counts"):
        outside_readout(native, survey)


@pytest.mark.parametrize("value", [True, -3, 144.0])
def test_requires_positive_integer_source_counts(readings, value):
    native, survey = readings
    native["source_counts"]["equal"]["-1,0"] = value
    with pytest.raises(ValueError, match="positive integer multiplicities"):
        outside_readout(native, survey)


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
