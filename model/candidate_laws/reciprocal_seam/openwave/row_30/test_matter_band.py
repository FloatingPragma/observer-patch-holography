"""Independent finite-screen and long-wavelength controls for the material bands."""

from math import pi, sqrt, tau

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_30 import matter_band as band


def test_native_squared_operator_is_the_six_translation_stencil():
    # Apply the full native operator twice to every address. The two-hop
    # continuations of a neutral stock lie on the address's own sublattice.
    size = 9
    h = band.material_generator(size)
    twice_centered = 2 * h - 51 * eye(h.shape[0])
    cells = np.arange(h.shape[0]).reshape(size, size, 2)
    expected = 3 * np.eye(h.shape[0], dtype=int)
    for step in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)):
        target = np.roll(cells, step, axis=(0, 1))
        expected[target.ravel(), cells.ravel()] += 1
    np.testing.assert_array_equal((twice_centered @ twice_centered).toarray(), expected)


def test_cell_counts_and_continuum_at_both_valleys():
    for sign in (-1, 1):
        u, v = -sign * tau / 3, sign * tau / 3
        assert band.band_frequency(u, v) < 1e-14
        for du, dv in ((0, 0.06), (-0.08, 0.08), (0.04, 0.07), (0.1, 0)):
            leading = sqrt(du**2 + dv**2 - du * dv) / 2
            assert abs(band.band_frequency(u + du, v + dv) - leading) <= (du**2 + dv**2) / 4
    for size, expected_zeros in ((11, 0), (12, 4), (13, 0)):
        energies = np.linalg.eigvalsh(band.material_generator(size).toarray())
        assert np.count_nonzero(abs(energies - band.CARRIER) < 1e-10) == expected_zeros
        assert abs(energies.min() - 24) < 1e-10


def test_real_space_massive_and_flat_sectors_have_different_transport():
    # Both transverse settings have the same half-unit gap. Fourier transform
    # only along n, starting with the tag on A in the m=0 column.
    size = 12
    h = band.material_generator(size)
    for v_index in (0, size // 2):
        incoming = np.zeros((size, size, 2), dtype=complex)
        incoming[0, :, 0] = np.exp(1j * tau * v_index * np.arange(size) / size) / sqrt(size)
        evolved = expm_multiply(-1j * (h - band.CARRIER * eye(h.shape[0])), incoming.ravel())
        positions = (abs(evolved.reshape(size, size, 2))**2).sum(axis=(1, 2))
        if v_index:
            # At v=pi the within-column hops cancel; each occupied A couples
            # only to the B address one column to its left.
            np.testing.assert_allclose(positions[[0, -1]], [np.cos(0.5)**2, np.sin(0.5)**2], atol=2e-14)
            assert positions[1:-1].sum() < 1e-24
        else:
            assert positions[1:-1].sum() > 0.005


def test_deposited_refinements_follow_the_direct_bipartite_generator():
    record = band.report()
    assert matches(band.OUT, record)
    for row in record["refinements"]:
        size = row["cells_per_axis"]
        phases = np.exp(1j * tau * np.array(row["winding_indices"]) / size)
        # Extract the measured splitting directly from the two-row Hermitian
        # Fourier block using the three possible translations of a stock.
        edge_sum = 1 + phases.sum()
        h = [[25.5, -edge_sum / 2], [-edge_sum.conjugate() / 2, 25.5]]
        low, high = np.linalg.eigvalsh(h)
        squared = ((high - low) * size / (2 * tau))**2
        assert abs(squared - row["squared_frequency_in_scaled_clock"]) < 1e-10
        assert abs(squared - row["limiting_squared_frequency"]) <= row["absolute_error_bound"] + 1e-12
