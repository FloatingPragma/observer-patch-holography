"""Exact finite observability and separate checks on the registered guide."""

import json
from itertools import combinations
import numpy as np
import sympy as s

from . import guide_balance as g
from . import edge_action as a
from ..row_27 import seven_probe as p


def gaussian(m):
    # Every operation until the readers is dyadic and exact on this window.
    assert np.max(abs(m)) <= 64
    z = m * (1 << 26)
    assert np.all(z.real == np.rint(z.real)) and np.all(z.imag == np.rint(z.imag))
    return (
        s.Matrix(z.real.astype("int64")) + s.I * s.Matrix(z.imag.astype("int64"))
    ) / (1 << 26)


def row(h):
    return s.Matrix(
        [
            list(h.diagonal())
            + [v for i, j in combinations(range(7), 2) for v in h[i, j].as_real_imag()]
        ]
    )


def cards():
    F = gaussian(a.F)
    out = [s.eye(7)]
    x = out[0]
    for _ in range(3):
        x = (x * F).expand()
        out.extend([((x + x.H) / 2).expand(), ((x - x.H) / (2 * s.I)).expand()])
    return out


def test_exact_dimension_and_two_hidden_directions():
    v = cards()
    assert s.Matrix.vstack(*map(row, v)).rank() == 7
    F = gaussian(a.F)
    x, y = map(gaussian, g.directions())
    for m, square in ((x, 62), (y, 86)):
        assert m == m.H and m.trace() == 0 and (m * m).trace().expand() == square
        assert (F * m - m * F).expand() == s.zeros(7)
    keys = [(t, h) for t in range(5, 9) for h in (*g.ALL, *a.LAYERS[t % 4])]

    def restriction(K):
        return s.Matrix(
            [[(m * n).trace().expand() for n in v] for m in map(gaussian, g.effects(K))]
        )

    active = restriction(keys)
    assert active.rank() == 5
    assert active * s.Matrix(g.HIDDEN.T) == s.zeros(len(keys), 2)
    assert restriction(g.EXTRA) * s.Matrix(g.HIDDEN.T) == s.eye(2)
    assert [
        restriction([(t, h) for h in (*g.ALL, *a.EDGES)]).rank() for t in range(5, 9)
    ] == [6, 6, 6, 7]
    assert (
        restriction([(8, h) for h in ("A", "B", "C", "CD", "BF", "AB", "BC")]).rank()
        == 7
    )
    six = restriction([(8, h) for h in g.STILL])
    assert six.col_join(s.Matrix([[m.trace() for m in v]])).rank() == 7


def test_arbitrary_input_certificate():
    # Full 49x49 determinant over Q, including normalization. One direction per
    # Hermitian coordinate suffices. Doubling the off-diagonal entries preserves rank.
    keys = g.route() + list(g.EXTRA)
    assert len(set(keys)) == len(keys) == 49
    measured = [gaussian(m) for m in g.effects(keys)]
    assert s.Matrix.vstack(*(row(m) for m in measured)).det(method="domain-ge") != 0
    for m in map(gaussian, g.directions()):
        assert all((m * n).trace().expand() == 0 for n in measured[:-2])
    receivers = g.receiver()
    late = [gaussian(q[2] - q[3]) for q in receivers]
    # Replacing both inactive prices by these two independent readings also works.
    assert (
        s.Matrix(
            [[(m * gaussian(x)).trace().expand() for x in g.directions()] for m in late]
        )
        == s.Matrix([[-7, 1], [-4, 2]]) / 16
    )


def test_same_spectrum_and_current_but_different_receivers():
    m = gaussian(g.same_frequencies())
    assert m.H == m and (m * m).trace().expand() == 28
    assert (4 * s.eye(7) + m).is_positive_definite
    assert (4 * s.eye(7) - m).is_positive_definite
    assert all((m * b).trace().expand() == 0 for b in cards())
    for t in range(9):
        u = gaussian(
            g.f.propagator(a.LAYERS, t, 5).conj().T
            if t < 5
            else g.f.propagator(a.LAYERS, 5, t)
        )
        r = (u * m * u.H).expand()
        assert r.diagonal() == s.zeros(1, 7)
        for h in a.LAYERS[t % 4]:
            i, j = map(g.ALL.index, h)
            assert s.re(r[i, j]) == (s.Rational(1, 4) if t == 0 else 0)
    assert all((m * gaussian(n)).trace().expand() == 0 for n in g.effects(g.EXTRA))
    for q, k in zip(g.receiver(), (-3, 1), strict=True):
        assert (gaussian(q[2] - q[3]) * m).trace().expand() == s.Rational(k, 32)
    # This is an exclusion on the stated features, not on later single readings.
    assert g.simulate(g.same_frequencies(), [(9, "B")])[0] == 0.5


def test_six_versus_general_decoder_and_error_gains():
    assert g.report() == json.loads(g.OUT.read_bytes())
    o, m, six = g.still_map()
    assert np.linalg.norm(o @ six[:, 1:], 1) < 12.61
    assert np.linalg.norm(six[:, 1:], np.inf) < 21.51
    keys = g.route() + list(g.EXTRA)
    u = g.dual(g.effects(keys))
    for target, limit in (
        (g.solve(o, m)[None], 75.78),
        (m, 449.1),
        (g.receiver().reshape(-1, 7, 7), 6.084),
    ):
        weights = np.einsum("kij,aji->ka", target, u).real
        assert np.linalg.norm(weights, ord=np.inf) < limit
        np.testing.assert_allclose(
            np.einsum("ka,aij->kij", weights, g.effects(keys)),
            target,
            rtol=0,
            atol=2e-13,
        )
    for name, rho, steady in g.cases():
        data = g.simulate(rho, [(8, h) for h in g.STILL])
        projected = g.solve(six @ np.r_[1, data], m)
        if steady:
            np.testing.assert_allclose(projected, rho, atol=3e-14)
        if name.startswith("L"):
            np.testing.assert_allclose(projected, np.eye(7) / 7, atol=3e-14)
            assert np.linalg.norm(g.read(g.receiver()[0], projected - rho)) > 0.002


def test_blind_trials_and_separate_terminal_measurements():
    rng = np.random.default_rng(193)
    keys = g.route() + list(g.EXTRA)
    u = g.dual(g.effects(keys))
    for rank in (1, 2, 5, 7):
        z = rng.standard_normal((7, rank)) + 1j * rng.standard_normal((7, rank))
        rho = z @ z.conj().T / np.linalg.norm(z) ** 2
        measured = g.simulate(rho, keys)
        expected = g.solve(measured, u)
        # Verify the first-hit predictions by a direct forward branch sum.
        for j, phase in enumerate((1, 1j)):
            arms, norm = p.stop(a.LAYERS, 13, monitor=True, phase=phase)
            actual = [
                np.linalg.norm(arms[k] @ z) ** 2 / (norm * np.linalg.norm(z) ** 2)
                for k in (7, 9, 11, 13, 0)
            ]
            np.testing.assert_allclose(
                g.read(g.receiver()[j], expected), actual, atol=3e-13, rtol=0
            )
