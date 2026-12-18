"""Read back the active journal, exercise corrupted packets and timed controls."""

import json
from pathlib import Path

import numpy as np
import pytest

from .. import candidate, observer
from . import bands, echo, hand, law, radar, receive, series


def saved(mod):
    return json.loads(Path(mod.__file__).with_suffix(".json").read_text())


@pytest.mark.parametrize("column", [0, 1, 2, 3])
def test_meter_is_in_chain(column):
    log, tape, book = candidate.simulate(0, 1801, meter=law.Arc())
    raw = observer.delivered(log, tape, book, 0, corner_bundle=True)
    assert raw[3] == receive.load(1801)[2]
    assert not {"seed", "x", "p"} & raw[0].keys()
    tape["rate"][1, 0, column] += 1
    with pytest.raises(ValueError, match="broken active chain"):
        observer.delivered(log, tape, book, 0, corner_bundle=True)


def test_bands_on_saved_records():
    out = bands.run()
    expected = saved(bands)
    assert out["blocks"] == expected["blocks"] == 23
    for a, b in zip(out["inputs"], expected["inputs"], strict=True):
        assert a["receipts"] == b["receipts"]
        if "powers" in a:
            np.testing.assert_allclose(a["powers"], b["powers"], atol=2e-7)
    for k in ["read", "se", "finite", "unordered"]:
        for name in out[k]:
            np.testing.assert_allclose(out[k][name], expected[k][name], atol=2e-6)


def test_home_hand_uses_past():
    for seed, r in saved(hand).items():
        log, tape, pair = receive.both(int(seed))
        assert pair == r["receipts"]
        clock = tape["rate"][:, log["faces"][0][0], 2]
        for n in [77, 87, 97]:
            assert hand.local(clock[:n])[1][-1] == hand.local(clock)[1][n - 76]
        tests = hand.compare(log, tape)
        for t, prior in zip(tests, r["tests"], strict=True):
            np.testing.assert_allclose(t["marks"], prior["marks"])
            np.testing.assert_allclose(t["double"], prior["double"])
        assert tests[0]["double"] < 0.25 < tests[2]["double"] < tests[4]["double"]


def test_wronskian_and_return_identities():
    t = np.arange(1, 101)
    angle = 0.03 * t
    units = np.linspace(1, 3, len(t))
    pair = (units * np.sin(angle), units * (np.cos(angle) + 0.3 * np.sin(angle)))
    np.testing.assert_allclose(
        hand.ratio(pair, [12, 18, 24, 30]), 0.25 / np.cos(0.18) ** 2
    )
    y = np.array([0.5, 0.8, 1.5])
    z = (y + 0.15) / (1 - 0.1 * y)
    result = echo.forecast(np.log(np.stack([y, z], axis=1)))
    np.testing.assert_allclose(result["coeff"], [0.15, 0.1])
    assert abs(result["errors"]["ds"]) < 1e-14


def test_receiver_calibration():
    archive = saved(radar)
    assert [r["silent"]["seed"] for r in archive] == [1804, 4804, 5804]
    for trial, reference in zip(archive, saved(echo), strict=True):
        r = echo.check(trial)
        assert r["transfers"] == reference["transfers"]
        assert r["control_drift"] < 1e-8
        assert abs(r["forecasts"]["log_ratio"]["errors"]["ds"]) < 0.003
        assert abs(r["forecasts"]["writes"]["errors"]["fixed"]) < 1e-14
    bad = archive[1]
    bad["disabled"][0]["back"] = 78
    with pytest.raises(ValueError, match="control"):
        echo.check(bad)


def test_five_pairs_one_history():
    live = saved(series)["active"]
    log, tape, h = receive.load("series")
    b = receive.load("series", radar.B)[2]
    assert h["active_sha256"] == b["active_sha256"]
    r = series.analyze(log, tape, dict(home=h, relay=b))
    for key in ["receipts", "emit", "receive", "turn", "back", "shots", "passes"]:
        assert r[key] == live[key]
    np.testing.assert_equal(np.subtract(r["back"], r["emit"]), np.full(5, 6))
    assert r["back"][-1] == r["passes"]
    assert r["forecast"]["log_ratio"][-1] is None
    assert r["quiet"]["rows"][-4]["wave"]["tv_upper"] < 0.00645
    for k in ["end_ratio", "local", "early", "narrow", "writes"]:
        for a, d in zip(r["forecast"][k], live["forecast"][k], strict=True):
            np.testing.assert_allclose(a["pairs"], d["pairs"], atol=1e-9)
    # Check every byte of the deposited control by both receiver seals.
    # A fresh floating point simulation can round a pointer differently.
    muted = saved(series)["muted"]
    control, tape, book = series.muted_record()
    for name, who in (("home", 0), ("relay", radar.B)):
        delivered = observer.delivered(control, tape, book, who, corner_bundle=True)
        assert delivered[3] == muted["receipts"][name]
    disabled = series.acquire(mute=True, reference=tape)
    for key in ("emit", "receive", "turn", "back", "shots", "passes", "strict"):
        assert disabled[key] == muted[key]
    for key in ("tx", "rx"):
        np.testing.assert_allclose(disabled[key], muted[key], atol=1e-9, rtol=0.)
    assert disabled["back"] == live["back"][:-1]
    assert disabled["turn"] == live["turn"][:-1]
    assert len(disabled["receive"]) > len(disabled["turn"]) + 1
