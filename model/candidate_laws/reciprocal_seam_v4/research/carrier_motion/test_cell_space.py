"""Receiver-level tests, pulse calibration, clock alignment and adversarial controls."""

from copy import deepcopy

import numpy as np
import pytest

from . import cell_probe as probe
from . import cell_space as reader
from . import cell_verify as verify

DATA = verify.load("probe")
CLOCK = verify.load("clock")
EXPECTED = verify.load("space")


def test_exact_quadrature_on_the_whole_frequency_space():
    s = np.arange(probe.D + 1)
    basis = np.exp(1j * np.outer(s, probe.PHASE))
    np.testing.assert_allclose(basis @ probe.weights(), -s * s, rtol=0, atol=2e-9)
    assert np.sum(abs(probe.weights())) == pytest.approx(probe.D**2)
    # One frequency beyond budget aliases to D-1 on all 120 settings.
    assert (
        abs(
            np.exp(1j * (probe.D + 1) * probe.PHASE) @ probe.weights()
            + (probe.D + 1) ** 2
        )
        > 200
    )


def test_neutral_echo_and_slow_triplet():
    from scipy.linalg import expm

    c = probe.charts
    h = c.booked_generators()
    opp = c._opposites()
    axes = h[:, :3, :3] - h[list(opp), :3, :3]
    gram = np.einsum("ijk,lkj->il", axes, axes).real / 2
    np.testing.assert_allclose(gram @ gram, 4 * gram, atol=1e-12)
    assert np.linalg.matrix_rank(gram, tol=1e-10) == 3
    assert any(abs(c.vertex(p)[4, 3]) > 0.05 for p in range(12))
    for i, j in enumerate(opp):
        d = expm(1j * probe.PHASE[23] * (h[i] - h[j]))
        a = np.eye(5)
        for q, r in enumerate(opp):
            if q < r and i not in (q, r):
                b = expm(1j * np.pi * (h[q] + h[r]))
                a = d @ b @ d.conj().T @ b.conj().T @ a
        np.testing.assert_allclose(a[3:, 3:], np.eye(2), atol=1e-13)
        np.testing.assert_allclose(a[:3, :3], probe.word(i)[23], atol=1e-13)
        first = np.fft.fft(probe.word(i), axis=0) / len(probe.PHASE)
        slope = np.einsum(
            "i,ijk->jk", 1j * np.fft.fftfreq(len(first), 1 / len(first)), first
        )
        np.testing.assert_allclose(slope, 8j * axes[i], rtol=0, atol=1e-11)


def test_tree_intertwiner_all_branches_and_time_stops():
    check = verify.validate()
    for team, panel in enumerate(check["panels"]):
        assert panel["max_full_detector_difference"] < 1e-10
        assert panel["max_site_probability_error"] < 5e-6
        assert panel["max_velocity_error"] < 0.00004
        assert panel["max_position_error"] < 0.00005
        assert panel["max_held_msd_residual"] < 0.00004
        assert panel["msd_error"] < EXPECTED["range_error"]
        s = probe.contrast(team)
        per_link = verify.b.ruler(verify.json.loads(verify.b.INPUT.read_bytes()), team)
        x = np.asarray(per_link["points"])
        np.testing.assert_allclose(
            -3 * s @ probe.weights() / 128,
            ((x[:, None] - x[None]) ** 2).sum(2),
            rtol=0,
            atol=1e-10,
        )


def test_frame_positive_third_component_and_shared_dates():
    data = reader.make()
    assert data["source"] == CLOCK["source"] == EXPECTED["source"]
    for panel, ck in zip(data["panels"], EXPECTED["panels"], strict=True):
        assert panel["survey"]["min_gram_lower"] > 0.031
        assert panel["third_velocity_singular_lower"] > 0.12
        assert panel["visits"] == [19, 20, 21, 22, 23]
        assert panel["probability_l2_error"] < 0.00005
        np.testing.assert_allclose(panel["positions"], ck["positions"], atol=1e-10)
        np.testing.assert_allclose(panel["velocities"], ck["velocities"], atol=1e-10)
    match = data["match"]
    np.testing.assert_allclose(
        np.asarray(match["orthogonal"]).T @ match["orthogonal"], np.eye(3), atol=1e-12
    )
    assert match["max_withheld_site_residual"] < 0.00007
    assert match["velocities_max_component_difference"] < 0.00013
    assert match["positions_max_component_difference"] < 0.000013
    # A changed appointment erases the time match.
    ck = deepcopy(CLOCK["receivers"][0])
    ck["dates"][data["panels"][0]["tags"][2]] = 2
    with pytest.raises(ValueError, match="clock"):
        reader.motion(DATA["panels"][0], ck, DATA)


def test_one_range_discriminates_and_one_does_not():
    predicted = verify.load("field")["from_seven_per_write"]
    for team in EXPECTED["panels"]:
        first, second, _ = team["survey"]["first_three_ranges"]
        for model in ("full", "centred"):
            assert abs(first - predicted[0][model]) < EXPECTED["range_error"]
        assert abs(second - predicted[1]["full"]) < EXPECTED["range_error"]
        assert abs(second - predicted[1]["centred"]) > 0.026
        lo, hi = team["survey"]["height_squared_if_triangular"]
        assert 0.034 < lo < verify.load("field")["normal_height2"] < hi < 0.036


def test_held_range_and_angle_controls_fail():
    bad = deepcopy(DATA["panels"][0])
    pair = EXPECTED["panels"][0]["survey"]["held"][0]["pair"]
    k = DATA["pairs"].index([i - 1 for i in pair])
    bad["range_counts"][k] = DATA["range_trials"] // 2
    with pytest.raises(ValueError, match="Independent range"):
        reader.ranges(bad, DATA)
    bad = deepcopy(DATA["panels"][0])
    bad["standards"][0] = bad["standards"][1]
    with pytest.raises(ValueError, match="Unresolved colour"):
        reader.motion(bad, CLOCK["receivers"][0], DATA)


def test_hidden_tapes():
    data = probe.sample()
    for i, team in enumerate(data["panels"]):
        stored = DATA["panels"][i]
        for k in ("range_counts", "standards", "first_writes"):
            assert (
                np.max(abs(np.array(team[k]) - stored[k]))
                < 1e-5 * DATA["amplitude_trials"]
            )
        for tag, d in team["unknown"].items():
            assert set(d) == {"pulses", "range"}
            assert len(d["pulses"]) == 6
            assert (
                abs(d["range"] - stored["unknown"][tag]["range"])
                < 1e-5 * DATA["range_trials"]
            )
