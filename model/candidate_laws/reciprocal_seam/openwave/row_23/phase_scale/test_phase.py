from itertools import combinations_with_replacement
from fractions import Fraction
import json
import numpy as np

from . import study as s

data = json.loads(s.FILE.read_bytes())
t, c, A, *_ = s.src.chart(1, False)
K = (c.toarray() / A) @ c.toarray().T
k, Y = np.linalg.eigh(K)
k, Y = k[-26:], Y[:, -26:]
nu = np.sqrt(k * (1 - k / 36))
R = 1 - k / 18 - 1j * nu / 3
F = Y * np.sqrt(9 * k / nu)
a, b = 3 * Y[[10, 26]] * (nu - 1j * k / 6) / np.sqrt(36 * k * nu)
threshold = 2 * nu[12] + float(
    Fraction(json.loads(s.prev.FILE.read_bytes())["inventory"]["price"])
)


def test_replay():
    assert s.run() == data


def test_certificate():
    G = np.array([F[x] * F[y] for x, y in [*s.PAIRS, (82, 82)]])
    assert np.linalg.svd(G, compute_uv=False)[-1] > 0.11
    z = data["locality"]
    w = F[82] ** 2 / R.real
    np.testing.assert_allclose(
        G.T @ (np.array(z["coefficients"]) / s.U), -w * R.imag, atol=2e-11, rtol=0
    )
    random = np.random.default_rng(123)
    for _ in range(30):
        r = np.exp(2j * np.pi * random.random(26)) * random.random(26)
        loss = (
            w.sum()
            - F[82] ** 2 @ r.real
            + np.array(z["coefficients"]) @ (G @ r.imag) / s.U
        )
        assert loss >= w @ abs(r - R) ** 2 / 2 - 2e-10


def test_mixed_weights():
    # Re-evaluate each crossing edge in the occupation lattice via both
    # matrix elements. Sum upward and downward contributions separately.
    q = 1 / 64
    for index, row in enumerate(data["mixed"]["readings"]):
        plus = np.ones(26) / (1 - q)
        minus = plus * q
        for k0 in range(3):
            for z in combinations_with_replacement(range(26), k0):
                n = np.bincount(z, minlength=26)

                def sign(u):
                    return (
                        -1
                        if (index == 1 and u @ (2 * nu) > threshold)
                        or (index == 2 and sum(u) == 2)
                        else 1
                    )

                for j in range(26):
                    if sign(n) == sign(n + np.eye(26)[j]):
                        continue
                    offset = 2 * (1 - q) ** 26 * q**k0 * (1 + n[j])
                    plus[j] -= offset
                    minus[j] -= q * offset
        corr = (F[82] ** 2) @ (R * plus + R.conj() * minus)
        assert abs(corr.real - row["raw"] / s.U) < 1e-10
        assert abs(corr.imag - row["kick"][-1] / s.U) < 1e-10
        assert (
            abs((F[82] ** 2 / R.real) @ (1 - plus + minus) - row["loss"] / s.U) < 1e-10
        )


def test_ordinary_and_hidden():
    for case in data["cases"]:
        d = a + case["orientation"] * b
        p = abs(d) ** 2
        x = np.exp(-p.sum())
        for r in case["rows"]:
            n = r["age"]
            z = 2 * F[82] * (d * R**n).real
            m = z.sum() - 2 * F[82] @ d.real
            assert abs(m - r["mean"][-1] / s.U) < 1e-10
            even = -2 * x * z.sum() * (p.sum() + p.sum() ** 2 / 2) if n % 2 else 0
            assert abs(even - r["mixed"][1] / s.U) < 1e-10
            change = 0
            if n % 2:
                for j, energy in enumerate(2 * nu):
                    if energy > threshold:
                        change -= 2 * x * z[j]
                    for i, t0 in enumerate(2 * nu):
                        if t0 <= threshold < t0 + energy:
                            change -= 2 * x * z[j] * p[i]
                        for other, t1 in enumerate(2 * nu):
                            if t0 + t1 <= threshold < t0 + t1 + energy:
                                change -= x * z[j] * p[i] * p[other]
            assert abs(change - r["mixed"][0] / s.U) < 1e-10


def test_two_remote_constraints():
    # Reconstruct the matrix elements on the vacuum-to-two subspace.
    # Flipping the two-particle sector gives no one-line phase signal.
    for i in range(26):
        assert abs(F[82, i]) * np.linalg.norm(F[[37, 78], i]) > 0.025
        for j in range(i + 1, 26):
            M = np.array([[F[82, i] * F[u, j], F[82, j] * F[u, i]] for u in (37, 78)])
            assert abs(np.linalg.det(M)) > 1e-6
            bad = M @ (-2 * R[[i, j]])
            assert np.linalg.norm(bad) > 0.003


def test_projection_loss():
    # For two-only reversal the radiation overlap is available in closed form.
    # Apply also a small phase where the quantitative bound is nontrivial.
    q = 1 / 64
    for word in [a, b, a + b, a - b]:
        A = np.vdot(word, word).real
        p2 = A * A * np.exp(-A) / 2
        for turn in (np.pi, 1e-5):
            loss = 1 - abs(1 - p2 + p2 * np.exp(1j * turn)) ** 2
            diff = abs(np.exp(1j * turn) - 1) ** 2
            norm = A * diff * (p2 + A * np.exp(-A))
            assert 0 <= loss <= norm
            assert np.max(abs(word) ** 2) < q
    assert data["mixed"]["miss"] == 800000
