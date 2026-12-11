"""Controls for the trivalent exchange and dual-face comparison."""

from math import cos, pi, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import band


def test_common_wave_identity_off_the_stripe():
    length, width = 24, 5
    incidence, boundary = band.chart(length, width)
    ell, m = np.indices((length, width))
    for a, b in ((1, 1), (2, -1), (5, 2), (-4, -2)):
        k, r = 2 * pi * a / length, 2 * pi * b / width
        wave = np.exp(1j * (k * ell + r * m)).ravel()
        gamma = 1 + np.exp(1j * (2 * k + r)) + np.exp(1j * k)
        lower = np.r_[wave, wave * gamma.conjugate() / abs(gamma)]
        x = (3 - abs(gamma)) / 2
        np.testing.assert_allclose(
            incidence @ (incidence.T @ lower) / 2, x * lower, rtol=0, atol=1e-13
        )
        np.testing.assert_allclose(
            boundary.T @ (boundary @ wave), 4 * x * (3 - x) * wave,
            rtol=0, atol=1e-13,
        )


def test_packet_moves_both_ways_and_the_gain_matters():
    full, half = band.report(), band.report(0.5)
    for k, row, alternative in zip(band.TILTS, full, half, strict=True):
        reverse = band.packet(-k)
        assert row["packet_drift"] > 0
        assert reverse["packet_drift"] == pytest.approx(-row["packet_drift"])
        assert reverse["packet_increment"] == pytest.approx(row["packet_increment"])
        assert alternative["packet_drift"] == pytest.approx(row["packet_drift"] / 2)
        assert alternative["packet_increment"] == pytest.approx(row["packet_increment"] / 2)
        assert reverse["tilt"] == pytest.approx(-k)
    assert full[0]["photon_recoil"] == pytest.approx(5.74848793)
    assert full[2]["pitch_recoil"] == pytest.approx(6.90220330)


def test_a_two_line_pitch_fit_misses_the_third():
    x = np.array([1 - cos(k) for k in band.TILTS])
    slope = np.diff((2 * band.C * np.array(band.TILTS)) ** 2 / x) / np.diff(x)
    gain = sqrt(slope[0])
    assert gain > sqrt(2)
    a, b, held = [band.line(k, gain)["pitch_recoil"] for k in band.TILTS]
    assert a == pytest.approx(b)
    assert held > b + 0.05


@pytest.mark.parametrize("gain", [0.5, 1, sqrt(2), 3])
def test_common_limit_and_planted_shell(gain):
    line = band.line(1e-5, gain)
    assert line["pitch_recoil"] == pytest.approx(6 / gain, rel=1e-9)
    assert line["photon_recoil"] == pytest.approx(6 / gain, rel=1e-9)
    mass = 6 / gain
    for k in band.TILTS:
        cp = band.line(k, gain)["photon_turn"] / band.H
        planted = np.hypot(mass, cp) - mass
        assert band.recoil(planted, cp) == pytest.approx(mass)


def test_unresolved_rest_and_nonclosing_wave():
    with pytest.raises(ValueError, match="positive increment"):
        band.recoil(0, 0)
    with pytest.raises(ValueError, match="lower band"):
        band.line(2 * pi / 3)
    with pytest.raises(ValueError, match="close"):
        band.packet(pi / 7)


def test_synchronous_compensation_by_direct_normal_modes():
    single, joint, _ = band.compensators(12, 4)
    _, boundary = band.chart(12, 4)
    values, modes = np.linalg.eigh((boundary.T @ boundary).toarray())
    assert abs(values[0]) < 1e-12 < values[1]
    lam = values[1:]
    omega = np.sqrt(lam * (1 - band.H**2 * lam / 4))
    kick = np.zeros(boundary.shape[0])
    kick[0] = 3
    for expected in (single, joint):
        response = (boundary.T @ kick) @ modes[:, 1:]
        q = response**2 / (36 * lam * omega)
        assert np.exp(-q.sum()) == pytest.approx(expected, abs=1e-13)
        kick[[9, 47, 44]] = -1


def test_compensation_suppresses_soft_but_enhances_some_hard_modes():
    single, joint, ratio = band.compensators()
    assert single > joint
    assert ratio[0, 0] == 0
    np.testing.assert_allclose(ratio[[12, 24, 36], 0], [0.06752168, 7/9, 20/9])
