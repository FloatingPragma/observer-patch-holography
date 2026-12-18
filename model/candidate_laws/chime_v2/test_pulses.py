"""Timing records, optical controls and the exact plane ambiguity."""

import json
import numpy as np
import pytest
from . import pulse, pulse_read, relay, evidence, replay


def test_hashes_and_aperture():
    assert evidence.hashes() == json.loads(evidence.OUTPUT.read_text())["payloads"]
    assert replay.hashes() == replay.load(replay.ROOT / "results.json")["payloads"]
    log = json.loads((pulse.ROOT / "home.json").read_text())
    assert (
        len(log["faces"]) == 5120
        and log["passes"] == 409
        and log["stop_flags"][-1] != 3
    )
    with np.load(pulse.ROOT / "probe.npz") as data:
        _, nodes, g, f = pulse_read.extract(log, data)
    values, se = pulse_read.describe(g, f)
    assert nodes == [582, 1790, 12, 1793]
    delta = np.array(values["discrepancy"])
    assert abs(delta[1]) < se["discrepancy"][1] and delta[2] > 0.02 and delta[3] < -0.03
    predicted = pulse_read.prediction(log)
    for k in ["clock_q", "q_from_travel"]:
        assert np.max(np.abs(np.asarray(values[k]) - predicted[k])) < 0.005


@pytest.mark.parametrize("repeat", [False, True])
def test_real_relays_and_mute(repeat):
    log = json.loads((pulse.ROOT / "home.json").read_text())
    with np.load(pulse.ROOT / ("repeat.npz" if repeat else "relay.npz")) as raw:
        archive = dict(raw)
    summary = relay.analyze(log, archive, repeat)
    assert summary["correct"] == 128 and summary["false_alarms"] == 0
    for comparison in summary["settings"]:
        assert (
            abs(comparison["baseline_ratio"] - comparison["finite_prediction"])
            < 3 * comparison["baseline_se"]
        )
        assert comparison["baseline_ratio"] > comparison["flat"] + 0.2
    # Remove the response on the received stream. Recovery must fail.
    archive["center"][:, 0] = archive["center"][:, 1]
    assert relay.analyze(log, archive, repeat)["correct"] == 0
    archive["late"][3] -= 1
    with pytest.raises(ValueError):
        relay.analyze(log, archive, repeat)


def test_two_channels_do_not_determine_a_transverse_gain():
    # Differentiating F=1+lambda*(z/m)^2 leaves the first normal comparison unchanged.
    m = np.array([0.1, 0.3, 1.0, 2.0])
    phi = np.array([0.2, 1.0, -2.0, 0.0])
    slope = np.array([1.0, -2.0, -0.5, 1.0])

    def calibrated(z):
        return (phi + slope * z) / (1 + (z / m) ** 2)

    np.testing.assert_equal(calibrated(0), phi)
    dz = 1e-6
    np.testing.assert_allclose(
        (calibrated(dz) - calibrated(-dz)) / (2 * dz), slope, atol=1e-8
    )
    assert abs(0.8 * (1 + 0.6**2) - 1.088) < 1e-12
