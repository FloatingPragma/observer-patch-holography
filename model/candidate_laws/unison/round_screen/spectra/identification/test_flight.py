"""Cross-check every flight bound with the actual station rule."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import receive, transit
from model.candidate_laws.unison.round_screen.spectra.identification import flight


def test_missing_late_and_untriggered_readings_remain_unresolved():
    # Arithmetic controls. The 40-gap window ends at active write 41.
    signs = np.zeros((50, 2), dtype=int)
    faces = [[0, 1, 2]]
    bundle = np.zeros((len(signs), 3, 4))
    bundle[0, 0, 3] = 100.
    bundle[9, 1, 1] = 800.

    def output():
        return flight.assess(2, faces, bundle, signs)["markers"]

    assert output()["rate"]["missed"] == 1
    assert "upper" not in output()["rate"]
    bundle[40, 2, 1] = 800.
    assert output()["rate"]["last"] == 42
    assert "upper" not in output()["rate"]
    bundle[39, 2, 1] = 900.
    assert output()["rate"]["sites"] == [2]
    assert output()["rate"]["last"] == 41
    assert min(output()["rate"]["upper"]) > np.pi
    assert output()["high"]["missed"] == 2
    bundle[5, 2, 3] = 1.
    with pytest.raises(ValueError, match="launch"):
        output()


def test_deposited_pulse_receipts_agree_with_station_times():
    records = json.loads(Path(__file__).with_name("flight.json").read_bytes())
    for seed in transit.SEEDS:
        row = next(r for r in records["runs"] if r["run"] == f"L3-{seed}")
        log, tape, signs, receipts = receive.both_with_hands(seed)
        assert row["active"] == receipts["first"]["active_sha256"]
        result = flight.assess(3, log["faces"], tape["rate"], signs)
        times = transit.read_times(tape, result["source"])
        for name, marker in (("rate", "write"), ("pin", "crest")):
            latest = max(t[marker] for t in times.values())
            assert result["markers"][name]["last"] == latest+1
        for key, block in result["markers"].items():
            stored = row["markers"][key]
            for field in ("sites", "last", "missed", "threshold"):
                assert stored[field] == block[field]
            if "upper" in block:
                np.testing.assert_allclose(stored["upper"], block["upper"])


def test_same_clock_bound_for_every_marker_and_station():
    rows = json.loads(Path(__file__).with_name("flight.json").read_bytes())["runs"]
    assert len(rows) == 20
    assert sum(r["even"] is None for r in rows) == 7
    for row in rows:
        for key, block in row["markers"].items():
            if row["even"] is None:
                assert "upper" not in block
                continue
            assert block["missed"] == 0
            for value, axis in zip(block["upper"], ("even", "odd"), strict=True):
                panel = row[axis]
                assert value == block["last"]*panel["limit"]
                if row["run"].startswith("L4-"):
                    assert row["stations"] == 2561
                    assert block["last"] == (107 if key == "pin" else 103)
                    assert 3 in block["sites"]
                    assert value < np.pi
                    assert np.ceil(np.pi/panel["limit"]) >= 132
                    # Check the alternative gain bound at the limiting half turn.
                    step = np.pi/block["last"]
                    wing = max(panel[w]["upper"] for w in ("left", "right"))
                    growth = (1+np.cos(8*step))/(1+np.cos(72*step))
                    assert growth*panel["middle"]["lower"]/wing > (1.76 if key == "pin" else 2.05)
                elif not row["run"].startswith("L3-"):
                    assert value >= np.pi
