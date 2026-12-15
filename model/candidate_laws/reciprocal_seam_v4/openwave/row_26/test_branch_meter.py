"""Branch blindness, phase control and one-holder reconstruction certificates."""

import json
from itertools import product

from flint import arb, ctx, fmpz_mat
import numpy as np
import sympy as sp

from . import branch_meter as b
from .test_edge_work import enclose


def test_complete_terminal_blindness():
    z = b.Z
    np.testing.assert_array_equal(b.F @ z, z @ b.F)
    table = sp.Matrix(b.shots(b.basis())).applyfunc(lambda x: sp.Rational(float(x)))
    assert table.det() == sp.Rational(1, 262144)
    assert table * sp.Matrix(b.Z_COEFF) == sp.Matrix([0] * 6 + [sp.Rational(1, 2)])
    for t, i, j in product([9, 10], range(3), range(3)):
        u = b.r.cut(t, i, j)
        for group in b.BRANCHES:
            w = u[list(map("ABCDEFG".index, group))]
            assert not np.any(w @ z @ w.conj().T)
    assert b.one_site(0, 1, 1j) == 0
    assert b.one_site(0, 2, 1j) == -3 / 112
    assert b.one_site(1, 1, 1j) == -1 / 56
    for i in range(7):
        assert max(abs(b.one_site(i, j, 1)) for j in range(5)) == 0


def test_work_sign_at_all_cuts():
    with ctx.workprec(140):
        omega, core = enclose(32768)
        z = b.Z_COEFF
        w = [
            z[0]
            + sum(
                z[2 * k - 1] * (k * o).cos() - z[2 * k] * (k * o).sin()
                for k in (1, 2, 3)
            )
            for o in omega
        ]
        total = sum(x * y for x, y in zip(omega, w, strict=True))
        inside = sum(x * y for x, y in zip(core, w, strict=True))
        assert total > 1.513708 and total < 1.513710 and inside > 0.753
        assert (total - 2 * inside) / 4 > arb(89) / 100000


def exact_half(a, n):
    """Check the REAL 14×14 form of I/2−R†R using integer arithmetic."""
    f = 8 * b.F.copy()
    f[:, a] = 0
    real = np.block([[f.real, -f.imag], [f.imag, f.real]])
    np.testing.assert_array_equal(real, real.astype(int))
    r = fmpz_mat(real.astype(int).tolist()) ** n
    m = (
        fmpz_mat(np.eye(14, dtype=int).tolist()) * (8 ** (2 * n) // 2)
        - r.transpose() * r
    )
    return [
        fmpz_mat([[m[i, j] for j in range(k)] for i in range(k)]).det()
        for k in range(1, 15)
    ]


def test_thresholds():
    for i, n in enumerate([82, 27, 54, 27, 82, 82, 82]):
        assert min(exact_half(i, n)) > 0
        assert min(exact_half(i, n - 1)) < 0
        u, _ = b.extract(i, 7)

        def val(x):
            return sp.Rational(float(x.real)) + sp.I * sp.Rational(float(x.imag))

        assert sp.Matrix([[val(x) for x in row] for row in u]).det() != 0


def test_local_swaps_all_inputs():
    omega, v, _ = b.r.g.a.modes()
    data = b.receipt()
    assert data == json.loads(b.OUT.read_text())
    for a, n in enumerate([82, 27, 54, 27, 82, 82, 82]):
        assert data["arms"]["ABCDEFG"[a]]["first_half"] == n
        # Full register of memory slots + guide. Honour the order and the
        # back action of every swap, with one mark anywhere including memory.
        x = np.eye(89, 7, dtype=complex)
        for m in range(82):
            x[[a, 7 + m]] = x[[7 + m, a]]
            for e in ("CD", "BF", "DE", "AB", "DG", "BC"):
                i, j = map("ABCDEFG".index, e)
                x[[i, j]] = (x[[i, j]] + 1j * x[[j, i]]) / (1 + 1j)
        np.testing.assert_allclose(x.conj().T @ x, np.eye(7), atol=1e-13)
        y, r = b.extract(a, 82)
        np.testing.assert_allclose(x[7:], y, atol=1e-14)
        np.testing.assert_allclose(x[:7], r, atol=1e-14)
        m = b.decoder(y, 0.5)
        assert np.linalg.norm(m, ord=2) < 1
        np.testing.assert_allclose(m @ x[7:], np.eye(7) / np.sqrt(2), atol=1e-13)
        bad = np.array(data["arms"]["ABCDEFG"[a]]["early_record_on_quiet"]) / b.SCALE
        assert bad[:-1] @ omega > 0.18
        p = np.array(data["arms"]["ABCDEFG"[a]]["reports_with_miss"]) / b.SCALE
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=5e-11, rtol=0)
        np.testing.assert_allclose(p[:, -1], 0.5, atol=1e-10)
        ref = p.mean(axis=0)
        deficit = (
            (p - ref)[:, :7] @ omega + (p * np.log(p)).sum(axis=1) - ref @ np.log(ref)
        )
        np.testing.assert_allclose(
            deficit, (p * np.log(p / ref)).sum(axis=1), rtol=0, atol=5e-11
        )
        np.testing.assert_allclose(deficit, [0.00070758, 0.00059831], rtol=0, atol=5e-9)
        gradient = 16 * (p[1] - p[0])
        np.testing.assert_allclose(
            -np.log(p.mean(axis=0)) @ gradient,
            data["entropy_slope"] / b.SCALE,
            atol=3e-9,
        )
