"""No hidden line, independent full work, and exact geometry and controller tests."""

from fractions import Fraction as F
import json
import numpy as np
import sympy as sp
import pytest

from ..price_spectrum.coverage import PRIME, rank_mod
from . import study as m

record = json.loads(m.FILE.read_bytes())


@pytest.fixture(scope="module")
def chart():
    t, c, A, D, _, sha = m.src.chart(1)
    assert sha == record["archive_sha256"]
    links = [r["contact"] for r in record["rows"]]
    indices = [t.seams.index(tuple(sorted(ls))) for ls in links]
    signs = [1 if a < b else -1 for a, b in links]
    return c, A, D.toarray(), indices, signs


def test_replay():
    m.check(m.run(), record, m.TOL)


def test_exact(chart):
    c, A, _, idx, signs = chart
    rows = m.exact(c, A, idx, signs, [F(0)] * 7)
    r = [F(1) - 2 * w[0] for w in rows]
    gram = np.array(
        [
            [
                (r[abs(i - j)].numerator * pow(r[abs(i - j)].denominator, -1, PRIME))
                % PRIME
                for i in range(54)
            ]
            for j in range(54)
        ],
        dtype=np.int64,
    )
    assert rank_mod(gram[:53, :53]) == 53 and rank_mod(gram) == 53
    # Verify recurrence against the polynomial of the face step alone.
    C = sp.Matrix(c.toarray().astype(int).tolist())
    H = sp.diag(*[sp.Rational(6, int(round(6 * v))) for v in A]) * C.T * C
    t = sp.Symbol("t")
    coeffs = H.charpoly().all_coeffs()
    poly = sum(
        v * (-t / sp.Integer(9)) ** i * (1 - t) ** (2 * (27 - i))
        for i, v in enumerate(coeffs)
    )
    direct = sp.Poly(sp.cancel(poly / (1 - t)), t)
    q = [F(x) for x in reversed(direct.all_coeffs())]
    assert len(q) == 54 and m.digest(q) == record["annihilator_sha256"]
    assert sum(x * y for x, y in zip(r, q, strict=True)) == 0
    # A new line at the charge beat changes the null vector's squared norm.
    # Evaluate in high precision to avoid cancellation with the nearby DC root.
    g = sp.Rational(record["gap"]) / 6
    coeffs = list(reversed(direct.all_coeffs()))
    v = sum(x * sp.exp(sp.I * j * g).evalf(70) for j, x in enumerate(coeffs))
    assert abs(v) > sp.Float("1e-24")
    assert direct.eval(1) == 0


def test_full_square_and_held(chart):
    c, A, D, idx, signs = chart
    C = c.toarray()
    q = np.zeros(80)
    q[9] = -3
    q[[6, 11, 78]] = 1
    E0 = np.linalg.lstsq(D, q, rcond=None)[0]
    assert abs(E0 @ E0 / 18 - float(F(record["floor"]))) < 1e-14
    E = np.tile(E0[:, None], (1, 2))
    E[idx[0], 1] += 3
    assert abs(E[idx[0]].mean() - float(F(record["prompt_field"]))) < 1e-12
    B = np.zeros((len(A), 2))

    def cost(X):
        return (
            np.sum(X**2, axis=0) + A @ (B * B) - np.sum(B * (C.T @ X), axis=0) / 3
        ) / 18

    for n in range(301):
        if n < 54 or n in record["ages"]:
            base = cost(E)
            for j, e in enumerate(idx):
                out = E.copy()
                out[e] += np.array([3, -3]) if j == 0 else -signs[j]
                bill = (cost(out) - base).mean()
                bought = (
                    record["initial_bills"][n][j]
                    if n < 54
                    else record["rows"][j]["forecast_bills"][record["ages"].index(n)]
                )
                assert abs(bill - bought / m.U) < 2e-12
        B -= (C.T @ E) / (3 * A[:, None])
        E += C @ B / 3


def test_every_scale_vs_chart(chart):
    c, A, D, idx, signs = chart
    K = (c.toarray() / A) @ c.toarray().T
    P = D.T @ np.linalg.pinv(D @ D.T) @ D
    assert np.max(abs(P @ K)) < 1e-12
    for j, e in enumerate(idx):
        row = record["rows"][j]
        steady = P[e, idx[0]] * signs[j]
        assert abs(steady - float(F(row["static"]))) < 1e-13

        def compare(z):
            M = np.eye(len(K)) + z * K / (9 * (1 - z) ** 2)
            return np.linalg.solve(M, np.eye(len(K))[:, idx[0]])[e] * signs[j] / steady

        for decay, cost in zip(record["decays"], row["predicted"], strict=True):
            assert abs(compare(float(F(decay))) - cost / m.U) < 1e-10
        if j:
            assert abs(compare(row["half_continue"] / m.U) - 0.5) < 1e-9


def test_band_and_counterexample(chart):
    c, A, _, idx, _ = chart
    u, v, _ = np.linalg.svd(c.toarray() / np.sqrt(A))
    theta = np.arccos(1 - v[:-1] ** 2 / 18)

    def band(x):
        return np.cos(2 * x) ** 128 * (
            1 - (np.sin(250 * x) / (500 * np.sin(x / 2))) ** 2
        )

    g = float(F(record["gap"])) / 6
    alt = np.arccos((np.cos(theta) - 0.01 * np.cos(g)) / 0.99)
    weights = u[idx[0], :26] ** 2
    for x in (theta, alt):
        assert np.max(band(x)) < 4e-14
    assert (
        abs(
            weights @ (0.99 * band(alt) + 0.01 * band(g))
            - record["control_score"] / m.U
        )
        < 1e-11
    )
    assert abs(weights @ band(theta)) < 1e-13
    assert band(g) > 0.35 and np.min(band(np.linspace(0.006, 0.04, 1001))) > 0.35
    p = record["rows"][5]
    assert (
        min(p["observed"][1:3]) > 0.998 * m.U and max(p["control"][1:3]) < 0.992 * m.U
    )
