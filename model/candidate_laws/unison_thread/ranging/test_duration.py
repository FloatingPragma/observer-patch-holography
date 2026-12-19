"""The selection is independent of B's answers. The controls can fail."""

import json
import numpy as np
import pytest

from . import census, contrast, duration, packet


def test_three_contact_readers():
    for k in packet.keys():
        rows = duration.forward(k)[0]
        assert set(map(duration.identity, rows)) == census.events(k)
        assert len(rows) == len({(r["stations"][2], r["answer"]) for r in rows})
    assert json.loads(json.dumps(census.report())) == json.loads(
        (packet.HERE / "census.json").read_bytes()
    )


def test_scores_and_contact_holdout():
    scores = contrast.report()
    assert [v["new"]["n"] for v in scores["starts"].values()] == [228, 258, 218]
    assert [x["answer"] for x in scores["matched"]] == [25, 58]
    assert [x["sign"] for x in scores["matched"]] == [-1, -1]
    assert scores["log_vs_exchanged"] == pytest.approx(0.0150061979)
    for entry in scores["starts"].values():
        assert entry["uniform"] < duration.PAD
        assert entry["new"]["log"]["0.0"]["fixed"] > 15
    assert scores["starts"]["L3-1573003"]["new"]["log"]["0.0"]["free_upper"] < 0


def test_phase_envelope():
    rows = json.loads((packet.HERE / "duration.json").read_bytes())["starts"][
        "L3-1573001"
    ]["rows"]
    fresh = [r for r in rows if r["answer"] != r["reset"] + 2]
    z = np.array([np.array(r["real"]) + 1j * np.array(r["imag"]) for r in fresh])[:, 1]
    signs = np.array([r["sign"] for r in fresh])
    low, high = contrast.phase_bound(z, signs)
    assert 0 <= high - low <= 1e-5
    phases = np.exp(1j * np.linspace(-np.pi, np.pi, 8193))
    p = abs(z[:, 0, None] + z[:, 1, None] * phases) ** 2
    brute = np.log(np.where(signs[:, None] > 0, p, 1 - p) + duration.PAD).sum(0).max()
    assert low - 1e-4 <= brute <= high
    fresh[0]["sign"] = 0
    with pytest.raises(ValueError, match="missing"):
        contrast.score(fresh)
