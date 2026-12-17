"""Independent finite spectral sum, arrival markers, and held-out clocks."""

import json

import numpy as np

from . import cut_speed as s

RAW = json.loads(s.SIGNS.read_bytes())
RESULT = json.loads((s.HERE / "cut_speed.json").read_bytes())


def test_replay_and_signs():
    assert json.loads(json.dumps(s.make())) == RESULT
    assert RESULT["max_previous_lag_error"] < 1e-14
    assert RESULT["max_reciprocity_error"] < 1e-14
    assert RESULT["trial_count"] == 80


def test_opposite_band_spectral_check():
    # Midpoints pair k with 2π-k. Combining the bands leaves a Fourier
    # polynomial of degree at most n+1+d < 2048 at every recorded stop.
    m = 2048
    k = 2 * np.pi * (np.arange(m) + 0.5) / m
    u = np.sin(k / 2) ** 2
    c = np.cos(k / 2)
    q = np.sqrt(1 + u)
    eig = c * q - 1j * u
    coeff = (1 + c / q) / m
    paths = RAW["panels"]["A"]
    offsets = np.array(list(map(int, paths)))
    rows = coeff * np.cos(np.outer(offsets, k))
    bands = np.stack([rows, 2 * rows * u])
    signal = np.cumprod(np.vstack([np.ones(m), np.tile(eig, (770, 1))]), axis=0)
    ref = bands @ signal.T
    for j, d in enumerate(offsets):
        assert np.max(abs(ref[:, j] - np.array(s.read(paths, d)[:2]))) < 5e-13


def test_peak_and_crossing():
    assert RESULT["max_crossing_difference"] < 1e-13
    assert RESULT["max_timing_error"] < 1.3e-8
    assert RESULT["minimum_peak_gap"] > 3e-5
    for d, m in RESULT["fast"].items():
        assert abs(m["predicted"] - m["crossing"]) < 0.26
        assert abs(m["peak"] - m["predicted"]) < 1
        assert max(abs(i - m["peak"]) for i in m["pilots"]) <= 1
        assert m["bracket"][1] < 0 < m["bracket"][2]
        if int(d) >= 384:
            assert m["smoothed_share"] < 0.03
            assert abs(np.diff(m["scaled_real"])[0]) < 0.044
            assert abs(np.diff(m["scaled_imag"])[0]) < 0.03
    assert len(RESULT["active_returns"]) == 10
    for m in RESULT["active_returns"].values():
        assert 0.57 < m["raw_difference"] < 2.78
        assert -0.18 < m["corrected_difference"] < -0.09


def test_gaussian_and_frequency_orientation():
    for row in RESULT["smooth"]:
        assert row["absolute_error"] < 8e-7
        if row["N"] == 100:
            limits = RESULT["limits_local_root_linear"][str(row["phase"])]
            for k, r in zip(["local", "root", "linear"], limits, strict=True):
                assert max(abs(x - r) for x in row[k]) < 0.003
    w = s.read(RAW["panels"]["D"], 10)[2]
    assert s.smooth(w, 100, 1) < -1.76
    assert abs(s.smooth(w.conj(), 100, 1)) < 0.004
    assert s.smooth(w.conj(), 100, 1) == s.smooth(w, 100, -1)
    for t in RESULT["same_distance"].values():
        assert t["prediction_error"] < 4e-5
        assert abs(t["observed"]) < 1e-8
        assert t["symmetric_delay"] < -0.19
        assert t["angular_delay"] > 1.34


def test_asymmetric_moment_loss():
    t = RESULT["modular_timing"]
    h = np.array(t["tails_read"]["age_ratios"])
    p = np.array(t["tails_predicted"]["age_ratios"])
    z = np.array(t["fixed_stops"]["age_ratios"])
    assert t["tails_read"]["ratio_error"] < 5e-5
    assert abs(t["paired_first_moment"] + 0.98678) < 1e-6
    assert max(abs(h - p)) < 5e-6
    assert max(abs(h - t["echo"])) < 2e-8
    assert z[-1] - h[-1] > 0.036
    assert h[-1] - t["target"][-1] > 0.075
    a, b = t["last_lag"]
    assert abs(a - b) < abs(b) * 0.001
