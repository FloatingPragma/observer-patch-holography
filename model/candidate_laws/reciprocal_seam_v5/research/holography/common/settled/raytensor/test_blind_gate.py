"""Check two-sign thinning with integer arithmetic, native words and omitted counts."""

from fractions import Fraction as F
from itertools import combinations_with_replacement as mono

import numpy as np
from sympy import Matrix

from . import blind_gate as b


def test_reported_axes_are_exact():
    # Gaussian integers at denominator 2^m, using the logical exchange identities.
    # Rows i,j acquire (a+b) +/- i(b-a). All four acquire their phase.
    for code, target in zip(b.WORDS, b.BASE, strict=True):
        u = np.eye(4, dtype=complex)
        for k in code:
            t = 2 * u
            if (k & 7) < 6:
                i, j = b.path.PAIRS[k & 7]
                x, y = u[i], u[j]
                t[i], t[j] = x + y + 1j * (y - x), x + y + 1j * (x - y)
            for i in range(4):
                t[i] *= (1, -1j, -1, 1j)[(k >> (3 + 2 * i)) & 3]
            u = t
        # Products below 2^32, so integer operations are exact in binary64.
        q = u[:2].conj().T @ u[:2]
        e = q[::2, ::2] + q[1::2, 1::2] - 4 ** len(code) * np.eye(2)
        x, y, z = target
        np.testing.assert_array_equal(
            128 * e, 4 ** len(code) * np.array([[z, x - 1j * y], [x + 1j * y, -z]])
        )


def test_polynomial_identity_and_coordinate_obstruction():
    nodes = b.panel.design()[0]
    sites = np.rint(nodes * 16).astype(int)
    for d, rank in [(2, 10), (3, 20)]:
        poly = np.stack(
            [sites[:, m].prod(axis=1) for j in range(d + 1) for m in mono(range(3), j)]
        )
        assert Matrix(poly).rank() == rank
    for rep in b.SUPPORT:
        x = np.array([F(i, 16) for i in rep])
        seq = b.mixture(rep)
        assert sum(t for t, _, _ in seq) == 1 - (x @ x) / 4
        # Check away from both the discrete grid and physical ball.
        for v in [np.array([F(3, 13), F(-1, 5), F(3, 4)]), np.array([-1, -1, -1])]:
            kernel = 3 * (1 + x @ v) ** 2 + (1 - x @ x) * (1 - v @ v)
            val = sum(
                t * (128 + np.array(b.AXES[i]) @ v) * (128 + np.array(b.AXES[j]) @ v)
                for t, i, j in seq
            )
            assert val == kernel * 4096
        if any(rep):
            assert kernel < 0


def test_compiled_and_counted():
    probs, visits, tv = b.check()
    assert visits == 449 and tv > 0.11
    data = b.measured(probs)
    for label, targets in [
        ("ray", [1.37224489796, -1.56775510204]),
        ("mixture", [0.65306122449] * 2),
    ]:
        for target, (est, width) in zip(targets, data[label], strict=True):
            assert abs(target - est) < width < abs(est)
    seen = []

    def sign(i):
        seen.append(i)
        return 1

    assert b.accept(np.array([0.5, 0.5, 0]), sign, F(1, 8))
    assert len(seen) == 2
    assert not b.accept(np.array([0.5, 0.5, 0]), sign, F(15, 16))
    assert len(seen) == 2


def test_ideal_alternatives():
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    singlet = np.array([0, 1, -1, 0])
    p = np.outer(singlet, singlet) / 2
    for r in [0, 0.1, 0.6, 0.9, 0.999, 1]:
        a = (5 * r - 1) / (5 - r)
        z = np.eye(2) + r * pauli[2]
        effect = (3 * np.kron(z, z) + 4 * (1 - r * r) * p) / 16
        ev = np.linalg.eigvalsh(effect)
        assert ev.min() > -1e-14 and ev.max() <= 0.75 + 1e-14
        for v in [
            np.array([0.3, 0.4, 0.5]),
            np.array([0.2, 0.7, -0.4]),
            np.array([0, 0, -1.0]),
        ]:
            u = v[2]
            med = (
                (5 - r) ** 2
                / 12
                * ((1 + a * u) ** 2 - (1 - a * a) * (v[:2] @ v[:2]) / 2)
            )
            val = (
                5 * (1 + r) ** 2 / 12 * (1 + u) ** 2
                + 1.5 * (1 - r * r) * (1 - u * u)
                + med
            )
            rho = (np.eye(2) + np.einsum("k,kij->ij", v, pauli)) / 2
            target = 3 * (1 + r * u) ** 2 + (1 - r * r) * (1 - v @ v)
            assert abs(val - target) < 2e-14
            assert abs(16 * np.trace(effect @ np.kron(rho, rho)) - target) < 2e-14
