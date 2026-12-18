"""Independent sweeps of the acquisition clock, a known rest gap and record order."""

import json

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra import campaign, controls


def _fixture(level, gap=0.0, fixed=False, n=117):
    # The two independent sums 2 theta_0 and 2 theta_1 have exactly the
    # stipulated intercept. Higher synthetic sums need not be single poles.
    step = 0.13 if fixed else 0.13 / 2**level
    theta = np.hypot((np.arange(5) + 0.5) * step, gap / 2)
    age = np.arange(1, n + 1)
    return dict(
        level=level, seed=71, passes=n, train=min(64, 2*n//3),
        reports=dict(rate=np.cos(np.outer(theta, age - 0.5)).tolist(),
                     close=np.sin(np.outer(theta, age)).tolist()),
        receipts={key: dict(active_sha256=str(level)) for key in ("first", "last")},
    )


@pytest.mark.parametrize("gap", [0.0, 0.065])
def test_separate_optical_size_and_nonzero_gap(gap):
    results = controls.audit([_fixture(1, gap), _fixture(0, gap)])
    json.dumps(results, allow_nan=False)
    for trial in results["trials"]:
        assert all(not p["flags"] for p in trial["profiles"])
        assert all(p["flags"] for p in trial["shuffled"])
        for key in ("rate", "close"):
            assert trial["gap_squared"][key] == pytest.approx(gap**2, abs=1e-8)
    delta = results["adjacent"][0]["poles"]
    for key in ("alpha_00", "alpha_11"):
        assert delta[key]["rate"]["gap_squared"] == pytest.approx(gap**2, abs=1e-8)
    assert delta["alpha_00"]["close"]["ratio"] == pytest.approx(
        np.hypot(0.065, gap) / np.hypot(0.13, gap)
    )


def test_fixed_lines_detector_mutation_and_held_boundary():
    a, b = [_fixture(i, fixed=True) for i in range(2)]
    before = controls.audit([a, b])
    assert before["adjacent"][0]["poles"]["alpha_00"]["close"]["ratio"] == 1
    b["reports"]["close"][1][64:] = [-1.0] * (b["passes"] - 64)
    after = controls.audit([a, b])
    p = after["trials"][1]["profiles"][1]
    assert p["flags"] == ["held"]
    assert p["close"]["theta"] == before["trials"][1]["profiles"][1]["close"]["theta"]
    assert "alpha_11" not in after["adjacent"][0]["poles"]
    assert after["trials"][1]["gap_squared"] is None


def test_short_missing_and_bad_records():
    short = _fixture(0, n=11)
    d = controls.audit([short, _fixture(2)])
    assert d["trials"][0]["reason"] == "short record"
    assert not d["adjacent"]  # never silently compare levels two steps apart
    with pytest.raises(ValueError, match="duplicate"):
        controls.audit([short, short])
    short["receipts"]["first"]["active_sha256"] = "x"
    with pytest.raises(ValueError, match="different"):
        controls.audit([short])
    bad = _fixture(1)
    bad["reports"]["close"][0][4] = np.nan
    with pytest.raises(ValueError, match="finite"):
        controls.audit([bad])


def test_raw_archive_independent_of_campaign_decoder():
    log, tape, receipts = receive.both(1804)
    row = dict(campaign.read(log, tape, receipts), seed=1804, level=3)
    before = controls.audit([row])
    t = before["trials"][0]
    assert t["delta_from_monopole"] == pytest.approx(row["delta"], rel=0.001)
    assert abs(t["profiles"][1]["fractional_departure"]) < 0.001
    assert t["poles"]["alpha_00"]["rate"] == pytest.approx(
        2 * row["delta"] * row["fits"]["rate"][0]["energy"], rel=1e-6
    )
    assert before["levels"][0]["shuffled_passed"] == 0
    row.update(delta=91, lines=[], fits={"rate": []})
    assert controls.audit([row]) == before
