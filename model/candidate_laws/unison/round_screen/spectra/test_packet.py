"""Test the reader on artificial reports, independently of the no-launch result."""
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import geometry, receive
from model.candidate_laws.unison.round_screen.spectra import packet


@pytest.fixture(scope="module")
def bench():
    # Only the incidence is used from the older reference sphere.
    faces = json.loads((receive.ROOT / "1804" / "home.json").read_text())["faces"]
    chart = geometry.chart(faces)
    return chart, packet.paths(chart)


def _stimulus(chart, path):
    rate = np.zeros((packet.WIDTH, len(chart.area), 4))
    close = np.zeros((packet.WIDTH, len(chart.edges)))
    rate[np.arange(packet.WIDTH), path, 1] = 1000.0
    return {"rate": rate, "close": close}


def test_known_path_and_freeze(bench):
    chart, bank = bench
    tape = _stimulus(chart, bank[2])
    comparison = packet.forecast(packet.score(chart, tape), bank)
    assert comparison["passed"]
    # Same opening, then a localized stationary signal. Path choice is blind.
    tape["rate"][16:] = tape["rate"][15]
    frozen = packet.forecast(packet.score(chart, tape), bank)
    assert frozen["path"] == comparison["path"]
    assert frozen["training"] == comparison["training"]
    assert not frozen["passed"]


def test_stationary_and_launch(bench):
    chart, bank = bench
    tape = _stimulus(chart, 0)
    frame = packet.score(chart, tape)
    assert not packet.forecast(frame, bank)["passed"]
    with pytest.raises(ValueError, match="complete"):
        packet.forecast(frame[:-1], bank)
    tape["rate"][0, 0, 3] = 1.0
    with pytest.raises(ValueError, match="unforced"):
        packet.score(chart, tape)


def test_summary():
    result = json.loads(Path(packet.__file__).with_suffix(".json").read_text())
    rows = [w for t in result["trials"] for w in t["windows"]]
    assert len(rows) == result["total_windows"] == 26
    assert sum(t["active"] for t in result["trials"]) == 873
    assert sum(t["remainder"] for t in result["trials"]) == 41
    for t in result["trials"]:
        a, b = t["receipts"]["first"], t["receipts"]["last"]
        assert a["active_sha256"] == b["active_sha256"]
        assert t["fivefold_neighbourhood_size"] == 72
    assert sum(r["stationary_near_fivefold"] for r in rows) == 25
    for r in rows:
        assert r["gates"]["localized"] == (min(r["training"] + r["held"]) >= 1)
        assert r["gates"]["ordered"] == (r["shuffled_rank"] <= 10)
        assert r["gates"]["better_motion"] == (r["held_mean"] > max(r["controls"].values()))
        assert r["passed"] == all(r["gates"].values())
    assert sum(r["passed"] for r in rows) == result["passed"] == 0
