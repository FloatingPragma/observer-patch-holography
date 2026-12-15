"""Finite angular controls for the open-diamond argument in angular_strip.md."""

import numpy as np
from numpy.polynomial.legendre import leggauss


def basis(order):
    z, weights = leggauss(order)
    phi = 2 * np.pi * np.arange(2 * order) / (2 * order)
    n = np.stack(
        [
            np.ravel(x)
            for x in np.broadcast_arrays(
                np.sqrt(1 - z[:, None] ** 2) * np.cos(phi),
                np.sqrt(1 - z[:, None] ** 2) * np.sin(phi),
                z[:, None],
            )
        ],
        axis=1,
    )
    w = np.repeat(weights, 2 * order) * (3 / (8 * order))
    e = np.eye(3)[None, :, :] - n[:, :, None] * n[:, None, :]
    b = np.cross(np.eye(3)[None, :, :], n[:, None, :])
    return n, w, np.concatenate([e, b], axis=1)


def test_angular_gram_and_projection_of_local_tests():
    n, w, h = basis(12)
    gram = np.einsum("a,aij,akj->ik", w, h, h)
    np.testing.assert_allclose(gram, np.eye(6), atol=1e-13)
    assert np.max(abs(np.einsum("aij,aj->ai", h, n))) < 1e-14
    rng = np.random.default_rng(105)
    f = rng.normal(size=(29, 6))
    tx = rng.uniform(-0.34, 0.34, size=(29, 4))
    u = tx[:, 0, None] - tx[:, 1:] @ n.T
    assert np.max(abs(u)) < 1
    response = np.einsum("pj,ajl->pal", f, h)
    g = np.einsum("a,ail,pal->pai", w, h[:, :3], response)
    np.testing.assert_allclose(g.sum(axis=(0, 1)), f[:, :3].sum(axis=0), atol=1e-13)
    for k in (0.0, 0.2, 3.0, 22.0):
        phase = np.exp(1j * k * u)
        amplitude = np.einsum("pa,pal->al", phase, response)
        strip = np.einsum("pa,pai->i", phase, g)
        proj = np.einsum("i,ail->al", strip, h[:, :3])
        orthogonal = np.einsum("a,ail,al->i", w, h[:, :3], amplitude - proj)
        assert np.max(abs(orthogonal)) < 1e-13
        norm = np.sum(w[:, None] * abs(amplitude) ** 2)
        assert (
            abs(
                norm
                - np.vdot(strip, strip).real
                - np.sum(w[:, None] * abs(amplitude - proj) ** 2)
            )
            < 1e-10
        )


def test_nonuniform_control_and_magnetic_sign():
    n, w, h = basis(10)
    e = h[:, 1]
    mag = np.cross(n, e)
    np.testing.assert_allclose(mag, np.einsum("aij,aj->ai", h[:, 3:], e), atol=1e-14)
    # A symmetric trace-free quadrupole is orthogonal to both central triplets.
    grad = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    wave = np.einsum("aij,aj->ai", h[:, :3], n @ grad)
    centre = np.einsum("a,aij,aj->i", w, h, wave)
    np.testing.assert_allclose(centre, 0, atol=1e-14)
    moved = np.einsum("a,aij,aj->i", w * np.sin(n[:, 0] / 2), h, wave)
    assert abs(moved[1]) > 0.1
