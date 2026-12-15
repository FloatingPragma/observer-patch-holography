"""The nine outside words, independently read 27 labels and the finite bound."""

from math import log
import numpy as np
from . import outside_history as h
from . import exterior_balance as e
from .test_steady_source import interior


def readings(rho):
    u = e.labels("A")
    x = (u.conj().T @ e.triples(interior(rho))[0] @ u).diagonal().real
    w = h.histories(h.diagonal(rho))
    y = w.reshape((3,) * 6).sum(axis=(0, 1, 3, 4))
    return x, y, h.decode(w)


def entropy(x):
    return -np.sum(x * np.log(x))


def divergence(x, x0):
    return np.sum(x * np.log(x / x0))


def test_same_source_balance():
    beta = 2 * log(2) / 3
    q = np.repeat(e.VALUES, e.RANKS)
    rho = h.s.reference()
    x0, y0, p0 = readings(rho)
    w = np.exp(-beta * q)
    np.testing.assert_allclose(x0, w / w.sum(), atol=1e-14, rtol=0)
    r0 = y0.trace()
    np.testing.assert_allclose(
        y0, np.where(np.eye(3), r0 / 3, (1 - r0) / 6), atol=1e-14, rtol=0
    )
    k = 4 * beta / log(2 * r0 / (1 - r0))
    for arm, v in h.arms().items():
        delta = h.density(v) / 32
        for sign in (1, -1):
            x, y, p = readings(rho + sign * delta)
            assert np.min(x) > 0 and np.min(y) > 0
            assert abs(x @ q - p[3]) < 2e-13
            assert abs(y.trace() - (3 - p[1]) / 4) < 2e-13
            ds = entropy(x) - entropy(x0)
            de = entropy(y) - entropy(y0)
            control = beta * ((p[4] - p0[4]) / 2 - 4 * (p[0] - p0[0]))
            deficit = divergence(x, x0) + k * divergence(y, y0)
            assert abs(ds + k * de - control + deficit) < 2e-13
            assert deficit > 1e-10
            if arm == "total_fixed":
                assert abs(control) < 1e-13
                assert sign * ds > 7e-5 and -sign * de > 5e-5
            if arm == "repeat_fixed":
                np.testing.assert_allclose(y, y0, atol=1e-14, rtol=0)
                assert sign * ds > 9e-5
            if arm == "score_fixed":
                assert abs((x - x0) @ q) < 1e-13
                assert ds <= 1e-13
