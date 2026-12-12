"""Check signs, oscillator occupation, blind ages and ideal angle premises."""

from itertools import combinations_with_replacement
import json
import numpy as np
import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_04.ordinary_signal import (
    measure as m,
)


def test_receipt():
    r = json.loads((m.HERE / "result.json").read_bytes())
    assert r == m.run()
    for index, row in enumerate(r["records"]):
        assert (
            abs(row["residual"]) + row["weight_sum"] * r["moment_error"] / 4
            < r["residual_upper"]
        )
        assert row["n"] == r["single"]["rows"][index][0]
        assert abs(row["one_late"] + np.log(r["overlap"])) < 1e-10
    assert (
        r["fixed_replacement"]
        > r["relay_lower"]
        > r["single_relay_lower"]
        > r["single"]["number_upper"]
    )


def test_rank_and_source():
    chart, c, area, D, _, _ = m.local.src.chart(1)
    i = chart.seams.index((32, 70))
    j = chart.seams.index((52, 56))
    e = np.zeros(105)
    e[i] = 3
    steady = np.linalg.lstsq(D.toarray(), D @ e, rcond=None)[0]
    s = 0
    u = np.zeros(len(area))
    while s <= 4:
        assert abs(e[j] - (767 / 743580 if s == 4 else 0)) < 1e-13
        u -= c.T @ e / 3
        e += c @ (u / area) / 3
        s += 1
    r = json.loads((m.HERE / "result.json").read_bytes())
    assert abs(r["static_difference"] - steady[j]) < 1e-10
    # Independently check positivity of 9I-L on rational face coordinates.
    C = sp.Matrix(c.toarray().astype(int))
    matrix = 9 * sp.diag(*map(sp.Rational, chart.areas)) - C.T * C
    assert all(a > 0 for a in matrix.LDLdecomposition(hermitian=False)[1].diagonal())


def test_two_read_arbitrary_input():
    # An unrelated frame with a stationary binary term, one occupied
    # direction and an extra number state in any other mode.
    rng = np.random.default_rng(171)
    Q, _ = np.linalg.qr(rng.normal(size=(53, 52)))
    A = Q[:, :26] + 1j * Q[:, 26:]
    G, w, P = m.design(A)
    x = (rng.normal(size=26) + 1j * rng.normal(size=26)) / 30
    y = 2 * (A @ x).real
    d = 0.25
    M = G + np.outer(y + d, y + d) / 2
    assert abs(m.score(P, w, y / d, M)[0]) < 1e-9
    for k in range(26):
        V = 2 * np.outer(A[:, k], A[:, k].conj()).real
        assert abs(m.score(P, w, y / d, M + V)[0] - 1) < 1e-9
    # Shuffling the static labels keeps the radiation marginal fixed.
    shuffled = G + (np.outer(y, y) + np.full(G.shape, d * d)) / 2
    assert abs(m.score(P, w, y / d, shuffled)[0] - np.vdot(x, x).real) < 1e-9


def test_blind_relay_and_quanta():
    data = json.loads((m.HERE / "result.json").read_bytes())
    c = data["overlap"]
    # Compress the two incoming and desired vectors to their two-dimensional spans.
    inputs = np.array([[1, 0], [c, np.sqrt(1 - c * c)]])
    rho = np.array([np.outer(b, b) for b in inputs])
    _, vec = np.linalg.eigh(rho[0] - rho[1])
    weights = abs(inputs @ vec) ** 2 / 2
    best = sum(
        np.linalg.eigvalsh(sum(r * w for r, w in zip(rho, col, strict=True)))[-1]
        for col in weights.T
    )
    assert (1 - best) / 2 > data["relay_lower"]
    # Equal number distributions are not enough. Detectability uses
    # distinct number phases, verified on the first three sectors.
    t, c, a, _, _, _ = m.local.src.chart(1)
    f = m.local.Field(c.toarray(), a, t.seams, 1)
    products = [
        np.prod(p) for i in range(4) for p in combinations_with_replacement(f.phase, i)
    ]
    assert len(set(np.round(products, 10))) == len(products)
