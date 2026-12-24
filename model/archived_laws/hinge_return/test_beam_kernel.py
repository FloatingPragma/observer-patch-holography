"""Audit the fixed-reference obstruction separately from its calibration."""

from pathlib import Path
import json

from .beam_kernel import collect


def test_power_transfer():
    result = collect()
    assert result == json.loads(
        Path(__file__).with_name("beam_kernel.json").read_text()
    )
    assert result["rank"] == 8 and result["augmented"] == 9
    for label, record in result["changes"].items():
        assert record["rank"] == record["augmented"] == 5
        outside = label == "192-256"
        assert record["unchanged"] == (20 if outside else 0)
        assert record["failures"] == (0 if outside else 15)
