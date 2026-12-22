import gzip
import json
import math

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.word_matched_work import read_counts as reader


@pytest.fixture(scope="module")
def station():
    data = json.loads(gzip.decompress(reader.study.RECEIPT.read_bytes()))
    return next(iter(data["stations"].values()))


def test_work_scale_follows_clock_clicks(station):
    meter = station["work_meter"]
    reader.work_calibration(meter)
    scaled = {**meter, "gap": 2*meter["gap"], "gap_interval": [2*v for v in meter["gap_interval"]]}
    with pytest.raises(AssertionError):
        reader.work_calibration(scaled)


def test_unresolved_work_clock_rejects_a_consistent_cached_phase():
    n = reader.control_work.CLOCK_STARTS
    exposure = reader.control_work.EXPOSURE
    gap = math.pi / (4 * exposure)
    radius = 4 * math.sqrt(reader.study.controller.FAMILY_LOG / (2*n)) / exposure
    meter = {"plus": [n//2 + 1, n//2 + 1], "gap": gap,
             "gap_interval": [gap - radius, gap + radius]}
    with pytest.raises(ValueError, match="visibility"):
        reader.work_calibration(meter)


def test_matching_must_hold_for_the_full_word(station):
    bank = station["banks"]["0"]
    reference = reader.study.controller.source_bench().P0
    before, after = reader.source_counts(bank, reference)
    flags = np.array(bank["word_flag_counts"])
    # Pool the measured words while preserving every flag total, including
    # the charged trigger, the unmatched population and the admitted count.
    flags[2, 0] = flags[2].sum(axis=0)
    flags[2, 1:] = 0
    tv = np.abs(flags[2].sum(axis=1)/after - reference).sum()/2
    assert before == flags[1:].sum() and math.isclose(tv, 1 - reference[0])
    wrong = {**bank, "word_flag_counts": flags, "matched_word_reference_total_variation": tv}
    with pytest.raises(ValueError, match="twelve-tag distribution"):
        reader.source_counts(wrong, reference)


def test_empty_experiment_fails():
    with pytest.raises(ValueError, match="station"):
        reader.check({"stations": {}}, None, None)
