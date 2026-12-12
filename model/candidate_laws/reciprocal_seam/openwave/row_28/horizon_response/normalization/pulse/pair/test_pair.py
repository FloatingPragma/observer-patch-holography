"""Double passes, held and refreshed fields, and exact controls."""

import json
from math import pi, sqrt

import numpy as np

from . import read as r
from . import dark


def test_reproduce():
    assert r.read() == json.loads((r.HERE / "record.json").read_bytes())
    assert dark.read() == json.loads((r.HERE / "dark.json").read_bytes())


def test_single_mixed_and_fresh_field():
    # Use a discrete distribution and its explicit environment, distinct from c5.
    fields = [0.3, 9.5, 30.5]
    a = np.sqrt([0.1, 0.35, 0.55])
    psi = r.prepared()
    split = r.gate()
    for quarter in [True, False]:
        results = [r.propagate(x, quarter, split, psi) for x in fields]
        vectors = np.array([y[0] for y in results]) * a[:, None]
        joint = vectors.T @ vectors.conj()
        x = 2 * joint[2, 2].real
        m2 = 4 * abs(joint[1, 2]) ** 2
        assert 0 < m2 < x < 1
        kept = np.array([y[1] for y in results]) * a[:, None]
        shared = kept.T @ kept.conj()
        g = psi.reshape(4, 4)[np.ix_(r.CODE, r.CODE)].ravel() * sqrt(2)
        np.testing.assert_allclose(shared, x * r.projector(g), rtol=0, atol=2e-14)
        # Keep the joint law for every independent combination of taps.
        fresh = np.zeros((4, 4), complex)
        for u in vectors:
            for v in vectors:
                w = np.array([0, u[1] * v[2] / g[2], u[2] * v[1] / g[1], 0])
                fresh += r.projector(w)
        assert abs(fresh.trace() - x) < 1e-14
        assert abs(np.trace(fresh @ np.kron(r.ball.X, r.ball.X)) + m2) < 1e-14
        for phase in [0, pi / 2, 1.2]:
            cut = np.kron(r.UNIT, np.array([1, np.exp(1j * phase)]) / sqrt(2))

            def det(table):
                return np.linalg.det(cut @ table @ cut.conj().T)

            assert abs(det(shared)) < 1e-14
            assert abs(det(fresh) - (x * x - m2 * m2) / 16) < 1e-14
            assert abs(det(joint) - (x - m2) / 16) < 1e-14


def test_pure_intermediate_needs_the_extra_rotation():
    for p in [0.0001, 0.25, 0.75, 0.9999]:
        a, b = dark.blocks(p, False)
        c, d = dark.blocks(p, True)
        assert np.linalg.det(a) > 1e-6 and abs(np.linalg.det(c)) < 1e-14
        np.testing.assert_allclose(b, d, rtol=0, atol=1e-14)
        # No higher retained amplitude on both inputs with the blank exactly dark.
        v = np.array([sqrt(1 - p), sqrt(p)])
        bad = np.outer(v, [0, 1.001])
        assert np.linalg.eigvalsh(bad.T @ bad)[-1] > 1
