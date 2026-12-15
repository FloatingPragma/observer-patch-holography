"""Direct amplitude replay, sharp windows and an exact lower bound on the frame."""

import json
import numpy as np
import sympy as s

from . import edge_action as a
from . import leaf_clock as c


def frames():
    f = s.eye(7)
    for v in a.D.astype(int).T:
        d = s.Matrix(v)
        f = (f - (1 + s.I) * d * (d.T * f) / 2).expand()
    leaf = s.eye(7)[[0, 4, 5, 6], :]
    two = leaf.col_join(leaf * f)
    three = two.col_join((leaf * f * f).expand())
    return f, two, three


def test_rank_bounds_and_phase_certification():
    f, two, three = frames()
    h = s.Matrix([0, 0, s.I, 1, 0, 0, 0])
    assert two.nullspace() == [h]
    v = [h]
    for _ in range(6):
        v.append((f * v[-1]).expand())
    # Thus no eigenmode is orthogonal to h, and none is degenerate.
    assert s.Matrix.hstack(*v).det(method="domain-ge") == (1 + s.I) / 2048
    w = (three.H * three - s.eye(7) / 4).expand()
    assert all(w[:j, :j].det(method="domain-ge") > 0 for j in range(1, 8))
    # A single interval cannot certify a supplied nondegenerate phase.
    assert two[:4, :].rank() == 4


def test_exact_false_pi_signal_and_beat_calibration():
    f, two, three = frames()
    h = s.Matrix([0, 0, s.I, 1, 0, 0, 0])
    v = ((f + s.eye(7)).inv() * h).expand()
    assert (two * h).expand() == s.zeros(8, 1)
    y = (three * h).expand()
    assert (y.H * y).expand()[0] == s.Rational(9, 8)
    den = (v.H * v).expand()[0]
    assert den == s.Rational(1079, 50)
    np.testing.assert_allclose(
        np.array((v * v.H / den).expand(), complex), c.fake(), atol=1e-15
    )
    actual = c.residual(c.readings(c.fake()), -1)
    np.testing.assert_allclose(actual[:2], 0, atol=1e-14)
    assert abs(actual[2].sum() - float((y.H * y).expand()[0] / den)) < 1e-14
    assert c.report() == json.loads(c.OUT.read_bytes())


def test_leaf_identity_arbitrary_copies():
    rng = np.random.default_rng(126)
    selection = [a.flow.NAMES.index(j) for j in c.LEAVES]
    for k in (1, 4, 7):
        v = rng.normal(size=(7, k)) + 1j * rng.normal(size=(7, k))
        v /= np.linalg.norm(v)
        rows = c.readings(v @ v.conj().T)
        for z in (1, 1j, -1, np.exp(0.7j)):
            w = v
            for j in range(3):
                u = a.F @ w
                expected = np.sum(w[selection].conj() * u[selection], axis=1)
                np.testing.assert_allclose(c.overlap(rows[j]), expected, atol=1e-14)
                value = np.sum(abs((u - z * w)[selection]) ** 2, axis=1)
                np.testing.assert_allclose(c.residual(rows[j], z), value, atol=1e-14)
                w = u
            assert (
                np.linalg.norm(a.F @ v - z * v) ** 2
                <= 4 * c.residual(rows, z).sum() + 1e-13
            )
