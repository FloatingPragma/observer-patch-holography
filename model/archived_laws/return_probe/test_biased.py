"""An independent check of the biased real comparison and its frame changes."""

from itertools import product

from flint import ctx
import numpy as np

from ..return_vote.frames import ports
from . import biased, panel, read
from .test_hardware import projectors


def test_balance_and_every_input():
    p = projectors()
    sym = (np.eye(4) + np.eye(4)[[0, 2, 1, 3]]) / 2
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])

    def sigma(a):
        return np.einsum("i,ijk->jk", a, pauli)

    with ctx.workprec(128):
        for swap in (False, True):
            atoms = []
            for idx in range(3):
                x, y, z, d, c = biased.frame(swap, idx)
                trans = np.array([x, y, z], dtype=float)
                np.testing.assert_allclose(trans @ trans.T, np.eye(3), atol=1e-14)
                # Independent spinors. Their relative phase is fixed by x.
                sx, _, sz = map(sigma, trans)
                north = np.linalg.eigh(sz)[1][:, 1]
                south = sx @ north
                ray = np.sqrt((1 + float(d)) / 2) * np.kron(north, north) + np.sqrt(
                    (1 - float(d)) / 2
                ) * np.kron(south, south)
                atoms.append(np.outer(ray, ray.conj()))
            np.testing.assert_allclose(sum(atoms), sym, atol=1e-14)
            for u, v in product(ports, repeat=2):
                live = sym @ np.kron(p[u], p[v]) @ sym
                expected = np.einsum("aij,ji->a", atoms, live) / np.trace(live)
                law = read.transverse(u, v, rotate=not swap)
                np.testing.assert_allclose(expected, law, atol=1e-14, rtol=0)
                assert np.all((law == 0) | (law > 1e-6))


def test_endpoint_probabilities_and_orientation():
    for swap in (False, True):
        np.testing.assert_allclose(read.transverse(0, 0, rotate=swap), [0.8, 0.2, 0])
        np.testing.assert_allclose(
            read.transverse(0, read.opposite[0], rotate=swap), [0, 0, 1]
        )
    assert (
        abs(
            read.transverse(1, 1, rotate=True)[0]
            - read.transverse(1, 1, rotate=False)[0]
        )
        > 0.3
    )
    assert set(panel.SEEDS).isdisjoint(panel.NEXT)
