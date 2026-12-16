"""Check two appointments directly, with dyadic v4 turns and all two-tap columns."""

from itertools import product

import numpy as np
import sympy as sp

from . import single_stop as s


def test_two_tap_columns_at_the_observers():
    # The two input columns are unnormalized occupied wavefunctions for
    # sqrt(pi) times the primitive amplitudes (1,0) and (0,1).
    for stop in (360, 361):
        field = s.d.evolution(stop)
        left, right = [field[t] for t in (360, 362)]
        x, y = (np.outer(z[:, 0], z[:, 1]) for z in (left, right))
        plus, minus = (x + y) / np.sqrt(2), (x - y) / np.sqrt(2)
        plus, minus = abs(plus) ** 2, abs(minus) ** 2
        np.testing.assert_allclose(
            [plus.sum(), minus.sum()], [7 / 8, 9 / 8], atol=1e-13, rtol=0
        )
        a = s.d.TAP
        outer = np.ix_([a, a + 1], [a, a + 3])
        if stop == 360:
            assert np.all(9 * minus <= 25 * plus + 1e-14)
            np.testing.assert_allclose(
                [plus[outer].sum(), minus[outer].sum()],
                [9 / 64, 25 / 64],
                atol=1e-14,
                rtol=0,
            )
            continue
        np.testing.assert_allclose(
            [plus[outer].sum(), minus[outer].sum()],
            [1 / 32, 13 / 32],
            atol=1e-14,
            rtol=0,
        )
        for i, j in ((1, 0), (0, 1), (1, 1), (1, -1)):
            coeff = np.array([i, j])
            for r in (1 / 4, 3 / 8, 1 / 2):
                p = abs(i * x + j * y) ** 2
                m = 0.5 + np.array([-1, 1, 3]) / 960
                a0, b0, c0 = (m - np.sqrt(1 - r * r) * (m * m + 0.25)) / (2 * r)
                target = (
                    4 * b0 / 3 * p[outer].sum()
                    + (a0 + b0 / 3) * p[a : a + 2, a + 1 : a + 3].sum()
                )
                target += (4 * c0 - a0 - 3 * b0) * p[
                    np.ix_([a, a + 1], [a - 2, a + 5])
                ].sum()
                moments = s.signs(np.array([360, 362]), coeff / np.sqrt(np.pi)) / 960
                np.testing.assert_allclose(
                    [4 * p[a : a + 2, a : a + 4].sum() / 3, target],
                    [moments[0], s.required(moments, r)],
                    atol=1e-11,
                    rtol=0,
                )


def test_exact_gate_arithmetic():
    # Local native A then B, axes numbered from the first original tap.
    def step(x, phase, sign):
        a, b = (1 - sign * sp.I) / 2, (1 + sign * sp.I) / 2
        out = {}
        for i, z in x.items():
            j = ((i - phase) ^ 1) + phase
            out[i] = out.get(i, 0) + a * z
            out[j] = out.get(j, 0) + b * z
        return {i: z.expand() for i, z in out.items()}

    def advance(x, n):
        for _ in range(abs(n)):
            x = step(step(x, 1, -1), 0, -1) if n < 0 else step(step(x, 0, 1), 1, 1)
        return x

    e = {0: 1 / sp.sqrt(2), 1: 1 / sp.sqrt(2)}
    d = {0: sp.S.Half, 1: sp.S.Half, 2: -sp.S.Half, 3: -sp.S.Half}
    e2, d2 = advance(e, -2), advance(d, -2)
    assert all((e2[i] - (1 + sp.I) * v / 4).expand() == 0 for i, v in e.items())
    assert [d2[i] / d[i] for i in range(4)] == [(-1 + sp.I) / 2, 0, 0, (-1 + sp.I) / 2]
    e1, d1, em, dm = advance(e, 1), advance(d, 1), advance(e, -1), advance(d, -1)

    def count(i, j):
        v = sp.Matrix([e1.get(i, 0) * d1.get(j, 0), em.get(i, 0) * dm.get(j, 0)])
        return (v.conjugate() * v.T).applyfunc(lambda a: sp.re(a.expand()))

    for ids, expected in [
        ((0, 3), [[8, -12], [-12, 20]]),
        ((1, 2), [[16, 0], [0, 4]]),
        ((-2, 5), [[0, 0], [0, 4]]),
    ]:
        assert sum(
            (count(i, j) for i, j in product((0, 1), ids)), sp.zeros(2)
        ) * 64 == sp.Matrix(expected)


def test_price_and_loss_controls():
    # Sharp minimax for positive site counts at the first appointment.
    n = 960
    gram = np.array([[1, -1 / 8], [-1 / 8, 1]])
    basis = np.linalg.cholesky(gram).T
    columns = np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2)
    p = np.array([9, 25]) / 64
    for radius in (None, 0.25, 0.375, 0.5):
        if radius is None:
            weights = np.ones(3)
        else:
            u = 0.5 + np.array([-1, 1, 3]) / n
            weights = (u - np.sqrt(1 - radius**2) * (u**2 + 0.25)) / (2 * radius)
        a, b, c = weights
        q = np.array([[a + b, -b], [-b, b + c]]) / 4
        targets = np.diag(columns.T @ q @ columns)
        gain = targets.sum() / p.sum()
        err = (9 * targets[1] - 25 * targets[0]) / 34
        assert err > 0
        np.testing.assert_allclose(gain * p - targets, [err, -err], atol=1e-15, rtol=0)
        effect = np.linalg.inv(basis.T) @ q @ np.linalg.inv(basis)
        assert 0 < np.linalg.eigvalsh(effect)[0] and np.linalg.eigvalsh(effect)[-1] < 1
        if radius is None:
            np.testing.assert_allclose(
                np.linalg.eigvalsh(effect), [2 / 7, 2 / 3], atol=1e-15, rtol=0
            )
            assert abs(err - 1 / 68) < 1e-15
    # Check the bounded ordered output for each realized outcome.
    radii = np.linspace(0.25, 0.5, 1001)
    u = 0.5 + np.array([-1, 1, 3])[:, None] / n
    a, b, c = (u - np.sqrt(1 - radii**2) * (u**2 + 0.25)) / (2 * radii)
    for score in (4 * b / 3, a + b / 3, 4 * c - a - 3 * b):
        assert np.all((score > 0) & (score < radii**2))
        assert np.all(np.diff(radii**2 - score) > 0)
