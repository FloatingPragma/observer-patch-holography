"""Mouth-resolved and whole-cell controls on the physical radius-two board."""

import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_30 import port_transfer as study


def test_three_incoming_mouths_have_three_orthogonal_images():
    board = study.port_board()
    h = study.generator(len(board.offsets) * 12, study.active_edges(board)).toarray()
    sources = [12*j + q for i, _, j, q in board.gateways if i == 0]
    incoming = h[:12, sources]
    np.testing.assert_array_equal(incoming.T @ incoming, np.eye(3) / 4)
    for column in incoming.T:
        # A local orbital containing that complete incoming amplitude is the
        # corresponding sharp mouth. Five internal seams carry it off that port.
        mouth = np.flatnonzero(column)
        assert len(mouth) == 1
        local = np.delete(h[:12, mouth[0]], mouth[0])
        assert local @ local == 5 / 4
    uniform = np.zeros(len(h))
    uniform[:12] = 1 / np.sqrt(12)
    direction = (h @ uniform).reshape(-1, 12)
    assert abs(np.linalg.norm(direction - direction.mean(axis=1, keepdims=True))**2 - 653/48) < 1e-12


def test_complete_owner_banks_against_a_direct_dense_replay():
    record = study.report()
    assert matches(study.OUT, record)
    board = study.port_board()
    # Construct the diagonal from each port's incident load-contrast and
    # odd-exchange readings. Every unlike swap moves the tag to the other port.
    h = np.zeros((len(board.offsets) * 12,) * 2)
    for a, b in study.active_edges(board):
        h[a, a] += 8.5
        h[b, b] += 8.5
        h[a, b] -= 0.5
        h[b, a] -= 0.5
    energy, modes = eigh(h)
    for bank in record["terminal_banks"]:
        psi = np.zeros(len(h))
        p = bank["source_port"]
        if p == "uniform":
            psi[:12] = 1 / np.sqrt(12)
        else:
            psi[p] = 1
        amplitudes = modes @ (np.exp(-1j * energy * bank["exposure"]) * (modes.T @ psi))
        probabilities = (abs(amplitudes.reshape(-1, 12))**2).sum(axis=1)
        np.testing.assert_allclose(probabilities, bank["owner_probabilities"], atol=5.1e-10, rtol=0)
        assert sum(bank["owner_counts"]) == record["shots_per_bank"]
        if bank["exposure"] == 4 and p in (0, 2, 8):
            neighbors = {mouth: peer for i, mouth, peer, _ in board.gateways if i == 0}
            # The full set of 99% intervals separates each intended receiver
            # from both wrong neighbors and the prediction on the contracted chart.
            bounds = record["simultaneous_99_probability_radius"]
            observed = np.array(bank["owner_counts"]) / record["shots_per_bank"]
            target = neighbors[p]
            assert observed[target] - bounds > 0.8
            assert all(observed[target] - observed[other] > 2 * bounds for other in neighbors.values() if other != target)
            assert abs(observed[target] - bank["contracted_owner_probabilities"][target]) > bounds
