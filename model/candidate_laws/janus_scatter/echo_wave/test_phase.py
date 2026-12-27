"""Cross the integer phase detector with repeated slot transfers and explicit projectors."""
from math import log

import numpy as np
import pytest

from ...janus.fields.transit.erasure import contacts
from .detector import opposite, propagate
from .phase import channel, evidence, identify, modes


@pytest.mark.parametrize("n", (20, 80))
def test_phases(n):
    edge = opposite(contacts(n))
    identity = np.eye(3*n, dtype=np.int64)
    u = propagate(identity, edge).T / 3
    rng = np.random.default_rng(413)
    x, b = rng.choice([-1, 1], size=(2, 17, 3*n))
    candidates = list(modes(edge))
    streams = []
    for mode in candidates:
        lam, rank, numerator, scale = mode
        p = numerator/scale
        q = np.linalg.matrix_power(3*u, 2) - 6*lam*u + 9*identity
        assert np.all(q @ numerator == 0)
        assert np.array_equal(numerator.T, numerator)
        assert np.array_equal(numerator @ numerator, scale*numerator)
        score = channel(edge, mode, x, b)
        streams.append(score)
        for t in range(5):
            ut = np.linalg.matrix_power(u, t)
            explicit = ((x @ p @ ut.T)*b).sum(axis=1)
            np.testing.assert_allclose(score[1][t], explicit, atol=1e-12)
            np.testing.assert_allclose(score[2][t], np.trace(ut @ p)/rank, atol=1e-12)
    for s in range(5):
        for other in range(5):
            if s == other:
                continue
            h = np.zeros_like(u)
            for lam, rank, numerator, scale in candidates:
                c = max(0., np.cos((s-other)*np.arccos(lam/3)))
                h += (np.linalg.matrix_power(u, s)-c*np.linalg.matrix_power(u, other)) @ (
                    numerator/scale)
            r = np.sum(h*h)
            assert np.sum(h*np.linalg.matrix_power(u, other)) < 1e-10
            assert np.sum(h*np.linalg.matrix_power(u, s)) == pytest.approx(r)
            z = np.maximum(-1, .3*np.sum((x @ h.T)*b, axis=1)/r)
            expected = sum(log(1+v+v*v/2) for v in z)-len(x)*log(1+.045*1.8/r)
            assert evidence(streams, s, other) == pytest.approx(expected, abs=1e-11)
    assert not identify(edge, candidates, x, b)["calls"]


def test_common_gain_alias():
    # The 80-home modes cannot distinguish this pair of counts by phase alone.
    g = 3/5
    p = g**8/(1+g**8)
    for lam in (-1, 1):
        angle = np.arccos(lam/3)
        response = p+(1-p)*g**8*np.exp(8j*angle)
        assert response == pytest.approx(2*p*(17/81)*np.exp(4j*angle))


@pytest.mark.parametrize("n", (20, 80))
def test_dual(n):
    from .mixture import dual, lower
    from .analysis import D, G

    edge = opposite(contacts(n))
    inv = dual(edge)
    matrix = np.eye(3*n)
    basis = []
    for _ in inv:
        basis.append(matrix.copy())
        matrix = propagate(matrix, edge)/3
    basis = np.array(basis).reshape(len(inv), -1)
    for t in range(5):
        h = np.array(inv[t], dtype=float) @ basis
        np.testing.assert_allclose(h @ basis.T/(3*n), np.eye(len(inv))[t], atol=1e-12)
        v = float(inv[t][t])
        assert h @ h/(3*n) == pytest.approx(v)
        tail = D*G**len(inv)*np.sqrt(v)
        assert tail < D*G**t
        assert lower(np.full(2048, tail), D*G**t, tail, 1.8*v/(3*n)) == 0
    assert lower(np.full(2048, D), D, tail, 1.8/(3*n)) > .9
