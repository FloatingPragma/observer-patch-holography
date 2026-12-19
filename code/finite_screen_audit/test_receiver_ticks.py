"""Check Norland E049 on the twelve ports under the specified uniform-edge walk."""

import numpy as np

from model.executable_model.carrier import CELL_SEAMS


def test_receiver_incident_clock():
    adjacency = np.zeros((12, 12), dtype=int)
    for i, j in CELL_SEAMS:
        adjacency[i, j] = adjacency[j, i] = 1
    eye = np.eye(12, dtype=int)
    shell2 = (adjacency @ adjacency > 0).astype(int) - eye - adjacency
    opposite = 1 - eye - adjacency - shell2
    assert np.all(opposite.sum(axis=0) == 1)
    # Each column fixes a receiver. Its own mark costs zero. The expected
    # tick increment at each edge draw before arrival is 5/30.
    ticks = 22 * adjacency + 28 * shell2 + 30 * opposite
    laplacian = 5 * eye - adjacency
    np.testing.assert_array_equal(laplacian @ ticks, 10 * (1 - 12 * eye))
    # Before the first tick only nonincident edges are drawn. At the first
    # tick the marker must already be next to the receiver to reach it.
    hits = 19 * adjacency + 3 * shell2 + opposite
    for receiver in range(12):
        remote = adjacency.copy()
        remote[receiver, :] = remote[:, receiver] = 0
        waiting = 10 * eye + np.diag(remote.sum(axis=0)) - remote
        np.testing.assert_array_equal(waiting @ hits[:, receiver], 222 * adjacency[:, receiver])
    # If one tick gave one fixed length, double centering the squared
    # distances would give a Gram matrix of rank at most three in R^3.
    center = 12 * eye - 1
    gram = -center @ (ticks**2) @ center
    # Exact rank 11. A polynomial with nonzero constant term annihilates
    # the Gram matrix on the sum-zero subspace, so it is invertible there.
    assert np.all(gram.sum(axis=0) == 0)
    # Keep three times the Gram matrix to clear the denominator.
    assert np.all(gram % 96 == 0)
    gram //= 96
    shifted = gram - 3 * 450 * eye
    polynomial = (gram - 3 * 184 * eye) @ (shifted @ shifted - 9 * 112500 * eye)
    np.testing.assert_array_equal(polynomial @ center, np.zeros_like(gram))
