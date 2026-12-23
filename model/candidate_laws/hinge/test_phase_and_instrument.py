"""Recompute the archived forecast and the separate signed-memory experiment."""

import json
from fractions import Fraction
from pathlib import Path

from . import phase_readout, signed_instrument

RECORDS = Path(__file__).with_name("records")


def test_two_frequency_forecasts_and_blur():
    runs = phase_readout.run()
    assert runs == json.loads((RECORDS / "phase_readout.json").read_text())
    assert sum(r["held_words"] for r in runs.values()) == 240
    assert set(runs["321"]["certified"]) & set(runs["881"]["certified"]) == {6, 10, 11, 18}
    assert sum(r["zero_defects"] for r in runs.values()) == 26
    for run in runs.values():
        assert run["positive_controls"] == run["zero_defects"]
        assert Fraction(run["smallest_control"]) > 0


def test_signed_parity_and_all_late_settings():
    result = signed_instrument.run()
    assert result == json.loads((RECORDS / "signed_instrument.json").read_text())
    assert result["parity"]["probability"] == "32/625"
    assert result["parity"]["repeat_XX_positive_given_parity"] == "1"
    assert result["separate"]["repeat_XX_positive_given_parity"] == "1/2"
    for row in result["bell"]["correlations"].values():
        a, b, c, d = map(Fraction, row)
        assert a + b + c - d == Fraction(14, 5)
