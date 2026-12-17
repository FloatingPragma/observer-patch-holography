"""Independent forward response, rational cuts and destructive controls."""

import numpy as np
import pytest
import sympy as sp

from . import light_wait as a
from . import packet_audit
from .test_motion import same, saved


def test_reader_then_spoof():
    r = a.make()
    same(r, saved("light_wait"))
    m, x, _ = a.decode(saved("light_wait_signs"))
    assert m.shape == (10, 2, 2, 10, 10)
    assert r["quality"]["settings"] == 17440
    for d in r["records"].values():
        assert d["P_prime_min"] > 7.2
        assert d["return_singular_values"][5] > 2 * d["return_allowance"]
    assert r["exterior"]["pilot_gap"] < 7e-8
    with pytest.raises(AssertionError):
        a.check_exterior(-x, saved("outer_returns"))
    with pytest.raises(AssertionError):
        a.check_exterior(x[:, [0, 1, 3, 2]], saved("outer_returns"))
    # Suppress only the held-out third contact.
    x[:, :, 2] = 0
    with pytest.raises(AssertionError):
        a.check_exterior(x, saved("outer_returns"))


def test_forward_kick():
    # Forward signed Gauss impulse followed by empty shears. This side
    # uses neither the pulled-back vacuum modes nor the release key.
    (c, area, indices, edges, _, _), _ = packet_audit.instrument(saved("outer_returns"))
    tree = np.stack([edges[e] for e in a.ext.EDGES])
    h = np.vstack(
        [saved("light_weyl_plan")["records"][lab]["weights"][:10] for lab in "PW"]
    )
    p = np.zeros((21, len(area)))
    p[:20, :6] = h[:, 8:]
    q = np.vstack([h[:, :8] @ tree, edges["VX"] / 3])
    field = -9 * c @ p.T
    magnetic = 9 * c.T @ q.T
    ids = [indices[4], indices[28], indices[29]]
    m, x, _ = a.decode(saved("light_wait_signs"))
    for n in range(4):
        np.testing.assert_allclose(x[:, n] - field[ids][:, [5, 15, 20]], 0, atol=1.5e-7)
        if n in (1, 2):
            form = (h @ np.vstack([tree @ field, magnetic[:6]])).T
            for l in range(2):
                sl = slice(l * 10, l * 10 + 10)
                np.testing.assert_allclose(
                    m[:, n - 1, l] - form[sl, sl], 0, atol=1.5e-7
                )
        magnetic = magnetic - (c.T @ field) / 3
        field = field + c @ (magnetic / area[:, None]) / 3


def test_exact_omitted_face_and_outside_rank():
    # Only a complete incident face list and its nearest neighbours
    # enter the two inner-to-inner responses.
    survey = saved("phase_chart")["support"]
    c = np.zeros((len(survey["field"]), len(survey["areas"])), int)
    for i, (*_, f, g) in enumerate(survey["field"]):
        c[i, f] = 1
        if g >= 0:
            c[i, g] = -1
    k = c[:, :6].T @ c
    keep = [*range(6), *(6 + np.where(np.any(k[:, 6:], axis=0))[0])]
    l = sp.Matrix(k[:, keep[6:]])
    assert (l * l.T).det() == 936
    g = sp.Matrix(k[:, :6])
    alpha = sp.diag(*(sp.Rational(1, 3 * survey["areas"][j]) for j in keep))
    K = g.row_join(l).col_join(l.T.row_join(sp.zeros(l.cols)))
    for f in range(6):
        y = sp.Matrix([sp.eye(len(keep)).row(i) for i in range(6) if i != f])
        z = sp.ones(5, 1) * sp.eye(len(keep)).row(f)
        r = (y - z).col_join(sp.zeros(5, len(keep)))
        p = sp.zeros(5, len(keep)).col_join(y)
        o = r * p.T - p * r.T
        assert o.det() == 1
        u, v = r, p
        stages = []
        for _ in range(2):
            v = v + u * alpha
            u = u - v * K / 3
            stages.append(o.inv() * (r * v.T - p * u.T))
        first, second = stages
        det = first.det()
        assert (
            det == 1 + sum(sum(g.row(i)) for i in range(6) if i != f) * alpha[f, f] / 3
        )
        assert det > 1
        assert (o - first.T * o * first).rank() == 2
        assert (second - first * first).rank() >= 3
        if f == 0:
            assert det == sp.Rational(34, 9)
            assert (second - first * first).rank() == 6


def test_control_with_unitary_leakage():
    # A proper unitary dilation with a genuine unseen complex direction
    # obeys the bound even when its return is nonzero.
    v = np.eye(6, dtype=complex)
    v[:2, :2] = [[0.6, 0.8j], [0.8j, 0.6]]
    np.testing.assert_allclose(v.conj().T @ v, np.eye(6), atol=1e-12)
    r = v[1:, 1:]
    s = (v @ v)[1:, 1:]
    assert (
        np.linalg.matrix_rank(s - r @ r)
        == np.linalg.matrix_rank(np.eye(5) - r.conj().T @ r)
        == 1
    )
    assert abs(np.linalg.det(r)) < 1


def test_return_read_without_exterior_layout():
    measured = saved("light_wait")["outer_return"]
    assert measured["minimum"] > 0.05824 and measured["allowance"] < 0.00162
    survey = saved("phase_chart")["support"]
    c = np.zeros((len(survey["field"]), len(survey["areas"])), int)
    for i, (*_, f, g) in enumerate(survey["field"]):
        c[i, f] = 1
        if g >= 0:
            c[i, g] = -1
    g = c[:, :6].T @ c
    assert np.array_equal(g[:, :6], measured["inner"])
    a = g[:, 6:]
    target = (a / (3 * np.asarray(survey["areas"][6:]))) @ a.T
    assert np.linalg.norm(measured["matrix"] - target, 2) < measured["allowance"]
