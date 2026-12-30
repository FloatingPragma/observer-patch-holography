"""Cross-check local time transfer without access to the release list."""

from pathlib import Path
from runpy import run_path

import pytest

ROOT = Path(__file__).parent
SURVEY = ROOT / "experiments/collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms/survey"
FREE = ROOT / "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/return_clock"
CLOCK = run_path(str(SURVEY / "rhythm.py"))


def test_joint_calibration_and_failed_door_forecast():
    run_path(str(SURVEY / "fit.py"))["check"]()


def test_unannounced_intervals_under_changed_inlets():
    assert sum(CLOCK["check"]().values()) == 43080


def test_remove_one_mark_or_assign_it_to_the_wrong_door():
    data = CLOCK["LAB"]["load"](SURVEY / "rhythm.json.gz")
    h = 1282
    word = bytearray.fromhex(data["a"]["012"][str(h)])
    chart = CLOCK["channels"](h, (0, 1, 2))
    answer = CLOCK["listen"](word, chart)[0]
    assert answer == (1, 3, 2, 7, 4, 1, 5, 6, 2, 7)
    a, b, k = chart
    with pytest.raises(AssertionError):
        CLOCK["listen"](word, (b, a, k))
    # Move one clock mark across the first science receipt. The per-channel
    # totals still match and only the order changed.
    i = word.index(b+3)
    assert i > 0 and word[i-1] == k+3
    word[i-1:i+1] = word[i-1:i+1][::-1]
    with pytest.raises(AssertionError):
        CLOCK["listen"](word, chart)
    del word[i]
    with pytest.raises(AssertionError):
        CLOCK["listen"](word, chart)


def test_free_return_clocks():
    lab = run_path(str(FREE / "read.py"))
    assert lab["load"](FREE / "forecasts.json.gz") == run_path(str(FREE / "predict.py"))["predict"]()
    scores = lab["check"]()
    assert sum(scores.values()) == 365
    assert sum(n for (_, d), n in scores.items() if d) == 113


def test_rate_and_trigger_controls():
    meter = run_path(str(FREE / "divider.py"))
    assert sum(meter["check"]().values()) == 18
    read = meter["count_at_two"]
    for source, answer in ((3, 14), (7, 0)):
        rows = meter["load"](FREE / "divider.json.gz")
        data = bytes.fromhex(rows[f"{source}/4/7"]["2"])
        with pytest.raises(ValueError):
            read(data[:data.index(4)])
        # Equalise the total lengths without changing the first return.
        assert read(data[:30]) == answer
        assert read(data[:data.index(4)+1]) == answer


def test_equal_length_phase_sums():
    lab = run_path(str(FREE / "phase.py"))
    assert sum(lab["check"]().values()) == 12
    raw = lab["load"](FREE / "phase.json.gz")
    for a, b, step in ((14, 5, 1), (22, 7, -1)):
        edge = lab["Q"](a, b)
        with pytest.raises(ValueError, match="Incompatible clock periods"):
            lab["calibration"](raw, edge)
        lab["calibration"](raw, edge + lab["Q"](step, 1000000))
