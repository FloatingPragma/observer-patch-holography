"""Inventory transfer and static exchange phase on Bernhard's two-lower path."""

import numpy as np
from scipy.linalg import expm

from ......dynamics import RATE
from ......openwave.row_23 import charged_edge


def test_each_oriented_cut_of_the_registered_release():
    s, sweep, *_ = charged_edge.apparatus()
    assert charged_edge.p.c.waves.step.PIN == (
        "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6")
    assert len(s.words) == 66 and len(s.layers) == 2
    path = charged_edge.p.PATH
    words = np.array(s.words)[:, [s.owners.index(a) for a in path]]
    _, vectors = charged_edge.spectrum(sweep)
    for k, edge in enumerate(s.edges):
        right = (words[:, path.index(edge[1]):] == 5).sum(axis=1)
        field = np.array(s.fluxes)[:, k]
        assert np.ptp(field-3*right) == 0
        assert np.ptp(right) <= 2
        # The same sweep may transport stock on a transient preparation.
        delta = sweep.conj().T @ (right[:, None]*sweep)-np.diag(right)
        assert np.max(abs(np.diag(delta))) > .4
        stationary = np.diag(vectors.conj().T @ delta @ vectors)
        assert np.max(abs(stationary)) < 2e-13

        # Twist only the exchange on this bridge. All other generators
        # and the electric diagonal are untouched.
        theta = .137
        twisted = np.eye(len(right))
        for layer in s.layers:
            h = s._generator(layer).astype(complex)
            if k in layer:
                moved = s.swaps[k]
                h[moved, np.arange(len(right))] -= RATE*np.expm1(
                    1j*theta*(field[moved]-field)/3)
            twisted = expm(-1j*h) @ twisted
        phase = np.exp(1j*theta*right)
        np.testing.assert_allclose(twisted, phase[:, None]*sweep*phase.conj(),
                                   rtol=0, atol=1e-13)
