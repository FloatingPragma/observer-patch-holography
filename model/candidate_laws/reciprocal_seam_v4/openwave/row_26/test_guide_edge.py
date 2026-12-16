"""Independent path replay, sector entropy and a held translation."""

from math import pi, sqrt

import numpy as np
from scipy.special import xlogy

from . import signed_marks as marks


def packet(indices, weights):
    """Build the two sets of backward profiles on the actual 3088 sites.

    QR retains orthonormal coordinates even when individual delayed taps
    are nearly dependent. Neither sign probabilities nor a Gram inverse
    enter the reconstruction.
    """
    sites, start = marks.guide.geometry(770)
    psi = np.zeros((sites, 2), dtype=complex)
    psi[start : start + 4] = marks.guide.PILOTS
    cols = []
    assert np.all(np.diff(indices) == 1)
    for n in range(indices[-1] + 1):
        if n >= indices[0]:
            cols.append(psi.copy())
        # F† undoes B first and A second.
        for offset in (1, 0):
            pair = psi[offset : sites - offset].reshape(-1, 2, 2)
            pair[:] = ((1 + 1j) * pair + (1 - 1j) * pair[:, ::-1]) / 2
    er, dr = [np.linalg.qr(x.T, mode="r") for x in np.moveaxis(cols, 2, 0)]
    return sqrt(pi) * (er * weights) @ dr.T


def entropy(p):
    return -xlogy(p, p).sum()


def test_translation_preserves_edge_but_changes_energy():
    spectra, energies = [], []
    for shift in (-1 / 32, 1 / 32):
        indices, weights = marks.shape(1 / 80, 960, shift)
        psi = packet(indices, weights)
        spectrum = np.linalg.svd(psi, compute_uv=False) ** 2
        spectra.append(spectrum)
        b = spectrum.sum()
        probs = spectrum / b
        assert abs(b - 0.144872937811) < 2e-11
        assert abs(entropy(probs) - 0.140106322595) < 2e-11
        assert abs(probs @ probs - 0.945248019150) < 2e-11
        assert pi * abs(weights).sum() ** 2 / b < 114
        stops, rates = marks.trials(1 / 80, 960, shift)
        c = rates["blank_chance"]
        assert abs(c * (1 + b) - 1) < 2e-12
        energies.append(
            2 * 960 * ((1 / 8 + stops / 960) @ (2 * rates["agree"] - 1)) / c**2
        )
    np.testing.assert_allclose(*spectra, rtol=0, atol=2e-12)
    np.testing.assert_allclose(
        energies, [12.9489312211, 14.6754553839], atol=5e-11, rtol=0
    )
    assert abs(energies[1] / energies[0] - 17 / 15) < 2e-12


def test_both_local_reductions_and_saturated_reference():
    indices, weights = marks.shape(1 / 80, 960)
    psi = packet(indices, weights)
    b = np.vdot(psi, psi).real
    occ = np.linalg.svd(psi, compute_uv=False) ** 2 / b
    edge = entropy(occ)
    p_star = 1 / (1 + np.exp(-edge))
    assert abs(p_star - 0.534969395888) < 1e-11
    for p in (0, b / (1 + b), p_star, 1):
        # The initial row and column are the local blanks. Both signs
        # give the same reductions, even before mixing.
        for sign in (-1, 1):
            state = np.pad(-1j * sign * sqrt(p / b) * psi, ((1, 0), (1, 0)))
            state[0, 0] = sqrt(1 - p)
            assert np.all(state[0, 1:] == 0) and np.all(state[1:, 0] == 0)
            for arm in (state, state.T):
                spectrum = np.linalg.eigvalsh(arm @ arm.conj().T).clip(0)
                np.testing.assert_allclose(
                    spectrum, np.sort(np.r_[1 - p, p * occ]), atol=2e-13, rtol=0
                )
                assert (
                    abs(entropy(spectrum) - entropy(np.array([p, 1 - p])) - p * edge)
                    < 1e-12
                )
        if p == p_star:
            assert abs(entropy(spectrum) - np.log1p(np.exp(edge))) < 1e-12


def test_one_lag_calibrations_and_hidden_sign():
    e, d = marks.guide.read(marks.guide.tapes(1))[1]
    np.testing.assert_allclose([e, d], [(1 - 1j) / 2, (1 - 3j) / 4], atol=2e-15, rtol=0)
    one = packet(np.array([1]), np.ones(1))
    assert abs(np.vdot(one, one).real - pi) < 1e-13
    # Two paths still agree about occupancy if the preparation sign on
    # the other pair is independently redrawn. Sign agreement then fails.
    idx, g = marks.shape(1 / 80, 960)
    blank, means = marks.launch(idx, g, idx, marks.blank())
    rates = (1 + np.array([-means, means])) / 2
    fresh = rates.mean(axis=0)
    independent = fresh**2 + (1 - fresh) ** 2
    paired = (rates**2 + (1 - rates) ** 2).mean(axis=0)
    assert 0 < blank < 1
    assert np.all(independent == 0.5)
    assert (paired - independent).max() > 0.0001
