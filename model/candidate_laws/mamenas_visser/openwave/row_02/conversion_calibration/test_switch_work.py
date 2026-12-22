import json
from pathlib import Path

import numpy as np

from .switch_work import SHOTS, acquire, residual, top_up


def test_top_up_preserves_energy_and_reverses_on_entire_meter_space():
    vector = np.arange(6).reshape(3, 2) + 1j
    energy = np.arange(3)[:, None] + np.arange(2)[None, :]
    np.testing.assert_equal(top_up(top_up(vector)), vector)
    np.testing.assert_equal(top_up(energy * vector), energy * top_up(vector))


def test_switch_and_changed_converter_on_every_original_start():
    result = acquire()
    assert result == json.loads(Path(__file__).with_name("switch_counts.json").read_text())
    for station in result["stations"]:
        assert len(station["panels"]) == 20
        for panel in station["panels"]:
            assert sum(r["count"] for r in panel["rows"]) == SHOTS
            interval = residual(panel, station["calibration"])
            if panel["mode"] in ("converter_off", "empty_switch"):
                assert interval is None
            elif panel["mode"] == "changed_converter_one":
                assert 0 < interval[0] < 0.25 < interval[1]
            else:
                assert interval[0] < 0 < interval[1]
            for row in panel["rows"]:
                assert row["sector"] + row["photons"] == 1
                if row["photons"] == 0:
                    assert (row["store"], row["switch"]) == (
                        panel["store_before"], panel["switch_before"])
                else:
                    assert row["store"] == row["switch"] == 0
