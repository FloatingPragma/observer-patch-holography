"""Independent kick and lab-frame checks of the translating four-stock packet."""

from math import pi

import numpy as np
import pytest
from scipy.linalg import block_diag

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import cloud, release


def test_analytic_fourier_response_of_all_six_currents():
    # Compute in a plane-wave basis without the vertex chart or its eigensolver.
    size = 12
    src = cloud.source(size)
    m, n = np.indices((size, size))
    a = np.exp(2j * pi * m / size)
    b = np.exp(2j * pi * n / size)
    lam = 9 - abs(1 + a + b)**2
    shape = 3 - 1/a - a/b - b
    curl = np.array([b - a, 1 - b, a - 1]) * shape / size
    incoming = curl * np.array([np.ones_like(a), a, b])
    radiative = lam > 1e-12
    w = lam[radiative]
    gap = np.sqrt(w * (1 - w / 36))
    z = np.vstack([curl, incoming])[:, radiative] / np.sqrt(36 * w * gap)
    actual = np.vstack([
        src.kicks,
        np.einsum("ijk,ik->ij", src.translations[:, 1:, 1:], src.kicks),
    ])
    np.testing.assert_allclose(actual @ actual.T, z @ z.conj().T, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        (actual * src.frequencies) @ actual.T,
        (z * (6 * np.arcsin(np.sqrt(w) / 6))) @ z.conj().T,
        atol=1e-13, rtol=0,
    )
    np.testing.assert_allclose(actual[:3].sum(axis=0), 0, atol=1e-13)
    np.testing.assert_allclose(actual[3:].sum(axis=0), 0, atol=1e-13)


def test_total_phase_block_against_all_lab_positions():
    # Use the full position construction with the same mode coordinates and
    # vacuum/one-photon displacement primitive. No momentum reduction in it.
    size = 4
    count = size**2
    k = pi / 2
    src = cloud.source(size)
    links, lifts = [], []
    _, first, second = src.translations
    for m, n in np.ndindex(size, size):
        rotation = np.linalg.matrix_power(first.T, m) @ np.linalg.matrix_power(second.T, n)
        lifts.append(np.exp(1j * k * (2*m + n)) * rotation / size)
        for (u, v), z in zip(cloud.SHIFTS, src.kicks, strict=True):
            i = m*size + n
            j = count + ((m+u) % size)*size + (n+v) % size
            links.append((i, j, rotation[1:, 1:] @ z))
    basis = block_diag(np.vstack(lifts), np.vstack(lifts))
    lab = release.compression(np.zeros(2 * count), src.frequencies, links)
    fiber = cloud.projected(src, k, 1.0)
    for full, small in zip(lab, fiber, strict=True):
        np.testing.assert_allclose(full @ basis, basis @ small, atol=1e-12, rtol=0)
    assert np.min(np.linalg.eigvalsh(fiber[1])) > -1e-12
    assert np.max(np.linalg.eigvalsh(fiber[1])) > 0.01


def test_disjoint_scale_intervals_and_sensitivity_limit():
    src = cloud.source()
    full, half = cloud.report(src), cloud.report(src, 0.5)
    for panel in (full, half):
        assert panel["weight"] > 0.73
        assert panel["joint_failure"] < 4e-11
        assert np.all(panel["photon"][1:, 1] < panel["photon"][:-1, 0])
        assert np.all(panel["pitch"][1:, 0] > panel["pitch"][:-1, 1])
        assert panel["pitch_scale_squared"][0, 0] > panel["pitch_scale_squared"][1, 1]
        assert panel["wider_pitch_test"][0, 0] < panel["wider_pitch_test"][1, 1]
    assert np.all(half["work"][:, 1] < full["work"][:, 0])
    assert src.parked_energy == pytest.approx(0.14100176695)
    with pytest.raises(ValueError, match="floor"):
        cloud.level(src, pi / 2, 2.0)


def test_a_positive_shell_with_unknown_common_conversion():
    cp = np.array([1.0, 2.0, 3.0])
    scale = 1.7
    energy = np.hypot(4.0, scale * cp) - 4.0
    bands = cloud.compare(energy[:, None] * [0.999, 1.001], cp, 0.001)
    assert np.all(bands[:, 0] < scale**2)
    assert np.all(bands[:, 1] > scale**2)
    with pytest.raises(ValueError, match="ordered"):
        cloud.compare(np.ones((3, 2)), cp, 0.001)
