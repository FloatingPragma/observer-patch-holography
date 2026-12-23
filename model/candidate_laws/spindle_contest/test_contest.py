"""Independent plane geometry and transition checks."""

import numpy as np
from scipy.integrate import quad
from . import replay


def unit(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def test_complex_bids_and_recharting():
    rng = np.random.default_rng(433)

    def draw(n):
        return unit(rng.normal(size=(n, 5)) + 1j * rng.normal(size=(n, 5)))

    n = 256
    x = draw(n)
    v = draw(n)
    P = (x * v.conj()).sum(axis=1, keepdims=True) * v
    a, b = unit(P), unit(x - P)
    flags = rng.random((n, 2, 2))
    t = flags[:, :, 0, None]
    z = np.exp(2j * np.pi * flags[:, :, 1, None])
    first = np.sqrt(t) * a[:, None] + np.sqrt(1 - t) * z * b[:, None]
    other = np.sqrt(1 - t) * a[:, None] - np.sqrt(t) * z * b[:, None]
    proposals = np.stack([first, other], axis=2).reshape(n, 4, 5)
    change, _ = np.linalg.qr(draw(5))
    for k in (1, 2):
        index = abs((x[:, None].conj() * proposals[:, : 2 * k]).sum(axis=2)).argmax(
            axis=1
        )
        chosen = proposals[np.arange(n), index]
        positive = abs((chosen * v.conj()).sum(axis=1)) ** 2 > 0.5
        for word, view in ((x, v), (x @ change, v @ change)):
            sign = replay.propose(word, view, flags[:, :k])
            np.testing.assert_array_equal(sign > 0, positive)
        # Compare actual lines up to phase.
        output = replay.update(x, v, sign)
        line = np.where(positive[:, None], a, b)
        np.testing.assert_allclose(
            abs((output * line.conj()).sum(axis=1)), 1.0, atol=2e-14
        )


def test_lune_and_sharp_laws():
    for theta in (0.01, 0.2, 0.4, 1.1, 1.53):

        def error(k):
            def density(t):
                ratio = t / np.tan(theta) / np.sqrt(1 - t * t)
                return k * t ** (k - 1) * np.arccos(min(1.0, ratio)) / np.pi

            return quad(density, 0, np.sin(theta), epsabs=1e-13, epsrel=1e-12)[0]

        np.testing.assert_allclose(error(1), theta / np.pi, rtol=0, atol=1.0e-11)
        np.testing.assert_allclose(
            error(2), np.sin(theta / 2) ** 2, rtol=0, atol=1.0e-11
        )
        assert error(1) > error(2) > error(3)


def test_certain_superposition():
    v = np.eye(5, dtype=complex)[[0, 0]]
    x = unit(np.array([[0, 1, 1j, 0, 1], [1, 0, 0, 0, 0]], complex))
    flags = np.random.default_rng(15).random((2, 2, 2))
    s = replay.propose(x, v, flags)
    np.testing.assert_array_equal(s, [-1, 1])
    np.testing.assert_allclose(replay.update(x, v, s), x, atol=2e-15)
