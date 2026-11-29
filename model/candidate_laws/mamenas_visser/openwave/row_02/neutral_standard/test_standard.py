"""Guard the counts-only charged weighing and the clock transfer."""
import json

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_02.neutral_standard import compare as study
from model.experiments.replay_comparison import check_replay


def test_stored_observer_comparisons():
    got = study.run()
    check_replay(got, json.loads((study.HERE / "results.json").read_bytes()))
    for lab in ("A", "B"):
        readings = got["charts"]["independent_charts"][lab]
        settings = readings["neutral_settings"]
        assert settings["unbroken"] is None
        assert settings["literal"]["mass_interval_MeV_c2"][0] > 0.58
        stop = got["clock_records"][lab]["stops"]["96"]
        assert readings["common_setting_per_matched_offer_at_96"]["gap_ratio"] == pytest.approx(
            settings["common"]["gap_ratio"] * stop["charged_accepted"] / stop["neutral_accepted"]
        )


def test_gap_ratio_is_independent_of_mass_standard():
    gap = {"rest_gap": 0.5, "gap_interval": [0.4, 0.6]}
    neutral = [2, 1, 3]
    first = study.compare(gap, neutral, 10.0)
    doubled = study.compare(gap, neutral, 20.0)
    assert first["gap_ratio_interval"] == doubled["gap_ratio_interval"] == [0.4 / 3, 0.6]
    assert first["gap_ratio"] == doubled["gap_ratio"] == 0.25
    assert doubled["mass_MeV_c2"] == 2 * first["mass_MeV_c2"]
    assert study.compare(gap, [0.1, -0.1, 0.3], 10.0) is None
