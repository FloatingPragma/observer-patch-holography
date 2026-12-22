"""Cross-check single-launch recovery and causal use of the filter."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import geometry, receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    impulse, messages, single,
)


def test_one_launch_predicts_another_placement_without_a_chart_or_a_twin(monkeypatch):
    folder = Path(__file__).parent
    records = json.loads((folder/"single.json").read_bytes())
    log, tape, receipts = receive.both(1804)
    reference = records["results"][0]
    assert receipts["first"]["active_sha256"] == reference["calibration"]["active"]
    monkeypatch.setattr(impulse, "paired", lambda *_: pytest.fail("paired calibration"))
    monkeypatch.setattr(geometry, "chart", lambda *_: pytest.fail("metric read by calibration"))
    # Withhold the opening and closing pin columns too.
    bundle = tape["rate"].copy()
    bundle[:, :, [0, 2]] = np.nan
    faces = log["faces"]
    matrix, _ = single.fit(faces, bundle)
    check = single.placements(matrix, faces, locate=True)
    assert check["disabled"] is check["quiet"] is None
    assert check["crests"] == [86, 94, 104, 112, 120]
    for row, expected in zip(check["answers"], reference["full"]["answers"], strict=True):
        assert row["ages"] == expected["ages"]
        for guess, saved in zip(row["picks"], expected["picks"], strict=True):
            assert guess["correct"] and guess["edge"] == saved["edge"]
            assert guess["opening"] == saved["opening"]
    short, _ = single.fit(faces, bundle[:24])
    assert single.placements(short, faces, locate=False)["disabled"] == 96
    bundle[2, 8, 3] = 1.
    with pytest.raises(ValueError, match="opening"):
        single.fit(faces, bundle)


def test_filter_bound_and_causality():
    top = 1.5
    taps = single.filter_coefficients(top)
    lam = np.linspace(0, top, 301)
    angle = np.arccos(1-lam/2)
    amplitude = abs(np.exp(-1j*angle[:, None]*np.arange(3)) @ taps)
    assert np.max(amplitude) == pytest.approx(top/2)
    assert amplitude[0] == pytest.approx(amplitude[-1])
    # A coherent background in the middle of the band overwhelms the
    # raw threshold but leaves a negligible filtered residual.
    n = 50
    incoming = np.r_[0., 0., 4., 7.*np.cos(np.arange(n-3))]
    own = np.sin(np.arange(n))
    k = np.arange(n)
    bits = np.isin(k, [4, 5, 6, 12, 14, 17, 33, 47, 49])
    expected = (np.flatnonzero(bits[:-2])+3).tolist()
    values = np.zeros((n, 2, 2))
    drives = (k % 3 == 2)*10.
    values[:, :, 1] = drives[:, None]*[1., -1.]
    # Grow a middle-band oscillation slowly so the first two samples
    # also satisfy the post-filter error condition.
    noise = .32*k*np.sin(angle[150]*k)
    values[:, 0, 0] = (np.convolve(drives, own)[:n]+np.convolve(bits, incoming)[:n]+noise)
    assert messages.decode(values, own, incoming)["hits"] != expected
    for end in range(1, n+1):
        output = single.listen(values[:end], own, incoming, taps)
        assert output["hits"] == [h for h in expected if h <= end]
        assert output["peak_error"] < output["threshold"]


def test_all_placements_and_series_include_the_failures():
    records = json.loads(Path(single.__file__).with_suffix(".json").read_bytes())
    flights = json.loads(Path(__file__).with_name("flight.json").read_bytes())
    original = json.loads(Path(messages.__file__).with_suffix(".json").read_bytes())
    assert len(records["results"]) == 4
    for row in records["results"]:
        launch = row["calibration"]
        flight = next(x for x in flights["runs"] if x["run"] == launch["run"])
        assert all(flight[k] == v for k, v in launch.items())
        assert row["short"]["disabled"] is not None
        assert row["full"]["quiet"] is row["full"]["disabled"] is None
        assert row["full"]["crests"] == [86, 94, 104, 112, 120]
        for station, lag in zip(row["full"]["answers"], (5, 9, 14, 18, 22), strict=True):
            assert station["ages"] == [77, 77+lag, 77+2*lag]
            first, second = station["picks"]
            assert first["correct"] and second["correct"] and second["margin"] > 5800
            assert second["error"] < .0071
        assert len(row["messages"]) == 10
        for trial in row["messages"]:
            baseline = original["bookings"][trial["name"]]
            assert trial["active"] == baseline["active"]
            for role in ("home", "relay"):
                output = trial[role]
                assert output["hits"] == baseline[role]["hits"]
                assert output["correct"] and output["ages"]
                assert output["threshold"]-output["error"] > 131
