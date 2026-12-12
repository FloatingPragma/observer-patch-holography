"""Finite margins, spectral leakage and the cost of a which-route record."""

from itertools import product
import json
from math import exp, log, pi
import numpy as np
from scipy.linalg import expm, polar
from model.candidate_laws.reciprocal_seam.openwave.row_13.bounded_drive import (
    drive as d,
)


def test_limits():
    r = json.loads((d.HERE / "result.json").read_bytes())
    b = r["store"]
    K, L, C = d.RADIUS, d.WIDTH, d.CAP
    den = int(b["denominator"])
    M = C + 12
    assert int(b["labels"]) == (den * (L + 2 * M) + 1) * (L + 2 * K + 1) ** 26
    assert b["initial_upper"] > M + L + 26 * (L + K) / den
    assert (17000 - C * log(2)) / 6 < log(float(d.TAIL))
    assert (5 * 10**6 + 1) * float(d.TAIL) ** 0.5 < float(d.EPS)
    for name in d.CASES:
        t = r[name]
        p = t["split_ppm"]
        change = t["apart"]["mean_change_upper"]
        assert 150 * p * change < 10**6 * d.UNIT < 150 * (p + 1) * change
        for key in d.FORMS:
            a = t[key]
            assert 0 < a["ideal_deficit_upper"] < a["exchange_deficit_upper"] < 10**6
            assert a["mean"]["upper"] < 9000 and a["sharp"]["upper"] < 17000
            assert a["bookings"] == sum(a["steps"]) < 10**6
            assert (150 * a["mean_change_upper"] < d.UNIT) == (key == "together")
    for cap, width in [(M * den, L * den), (K, L)]:
        for before, mid, end, b0 in product(
            [0, cap], [0, cap], [0, cap], [cap, cap + width]
        ):
            b1 = b0 + before - mid
            b2 = b1 + mid - end
            assert 0 <= b1 <= 2 * cap + width and 0 <= b2 <= 2 * cap + width
            assert b2 + end == b0 + before


def test_compression_and_return():
    # Two unequal prices. The retained number simplex cuts a tensor box.
    labels = [(i, j) for i, j in product(range(6), repeat=2) if 2 * i + 3 * j <= 10]
    lowering = []
    for k in range(2):
        a = np.zeros((len(labels),) * 2)
        for j, v in enumerate(labels):
            if v[k]:
                y = list(v)
                y[k] -= 1
                a[labels.index(tuple(y)), j] = np.sqrt(v[k])
        lowering.append(a)
    alpha = np.array([0.32 + 0.3j, -0.4 + 0.1j])
    b = sum(x.conjugate() * a for x, a in zip(alpha, lowering, strict=True))
    compressed = exp(-np.vdot(alpha, alpha).real / 2) * expm(b.conj().T) @ expm(-b)
    a = np.diag(np.sqrt(np.arange(1, 28)), 1)
    prod = [expm(x * a.T - x.conjugate() * a) for x in alpha]
    block = np.array(
        [[prod[0][i, p] * prod[1][j, q] for p, q in labels] for i, j in labels]
    )
    np.testing.assert_allclose(block, compressed, atol=1e-13)
    unit, _ = polar(compressed)
    np.testing.assert_allclose(unit.conj().T @ unit, np.eye(len(unit)), atol=1e-13)
    assert np.linalg.norm(compressed - unit) > 0.01
    # A retained number record dephases the paths on the same return test.
    paths = abs(unit[:, 0]) ** 2
    assert abs(paths.sum() - 1) < 1e-14
    assert paths @ paths < 0.8


def test_store_leakage():
    width = d.WIDTH
    psi = np.sqrt(2 / width) * np.sin(np.arange(1, width) * pi / width)
    for shift in [1, 2, 7, 14, 63, 255]:
        loss = 2 - 2 * psi[shift:] @ psi[:-shift]
        assert 0 < loss <= (pi * shift / width) ** 2 + 1e-15


def test_irrational_ticks():
    # Verify all 26 distinct floor bins by sign changes, without root isolation.
    import sympy as sp

    store = json.loads((d.HERE / "result.json").read_bytes())["store"]
    poly, _ = d.polynomial()
    k = int(store["denominator"])
    ticks = list(map(int, store["quantum_ticks"]))
    assert len(set(ticks)) == 26 and poly.degree() == 52
    for j in ticks:
        assert 2 * k < j < 6 * k
        assert poly.eval(sp.Rational(j, k)) * poly.eval(sp.Rational(j + 1, k)) < 0
