"""Check all integer separators and held T scores without trusting an optimizer."""

import json
from functools import cache
from math import exp

import numpy as np
from sympy import Matrix

from . import short_clock as m
from .test_visit_strings import BASIS, HIT, advance, initial


def polar(x, y):
    """Six probe choices from the two integer columns H and Y of each launch."""
    a, b = x[..., ::2], y[..., ::2]
    c, d = x[..., 1::2], y[..., 1::2]
    h, t = (a * a + b * b).sum(axis=-2), (c * c + d * d).sum(axis=-2)
    u, v = 2 * (a * c + b * d).sum(axis=-2), 2 * (b * c - a * d).sum(axis=-2)
    return np.stack(
        [h + t + u, h + t - u, h + t + v, h + t - v, 2 * h, 2 * t], axis=-2
    ).reshape(-1, 36)


@cache
def numerators():
    a, b = initial()
    occupied = np.array([7 in pair for pair in BASIS])[:, None]
    u, t = [], []
    for visit in range(1, 17):
        a, b = advance(a, b)
        t.append(polar(a * occupied, b * occupied)[0] * 4 ** (9 * (16 - visit)))
        if visit <= 8:
            x, y = a[None], b[None]
            for _ in range(7):
                x, y = advance(x, y)
                x, y = (
                    np.stack([z * ~HIT, z * HIT], axis=1).reshape(-1, 45, 12)
                    for z in (x, y)
                )
            u.append(polar(x, y).T * 4 ** (9 * (9 - visit)))
    # All probabilities share the denominator for 16 lists.
    den = 4 ** (59 + 16 * 9)
    assert (np.stack(u).sum(axis=-1) == den).all()
    return np.stack(u), np.stack(t), den


def exact(size):
    u, t, den = numerators()
    if size == 36:
        return u, t, den
    weights = np.zeros((5, 6, 6), dtype=int)
    weights[0, ::2] = [9, 9, 14] * 2
    weights[1, 1::2] = [7, 7, 18] * 2
    for i, c in enumerate((1, 0, -1), 2):
        delta = np.array([12, 12, -24] * 2) * c
        weights[i, 2] = np.array([12, 12, 24] * 2) + delta
        weights[i, 3] = np.array([12, 12, 24] * 2) - delta
    w = weights.reshape(5, 36)
    np.testing.assert_allclose(w / 192, m.panel(size), rtol=0, atol=1e-15)
    return w @ u, t @ w.T, den * 192


def test_exact_certificates_and_held_readings():
    data = json.loads(m.OUT.read_bytes())
    reg = m.home.P.prepare()
    assert all(data[k] == reg[k] for k in ("manifest", "extract"))
    assert data["homes"] == list(m.home.P.HOMES)
    assert (data["seed"], data["scale"]) == (m.SEED, 10**6)
    assert data["visits"] == list(range(2, 9))
    assert [r["vertices"] for r in data["runs"]] == [5, 36]
    native, remote = m.tables()
    assert 2 * 8 * (7 + 4) * exp(-21) < 1e-6
    for run in data["runs"]:
        size, n = run["vertices"], run["trials"]
        assert n == m.SIZES[size]
        u, t, den = exact(size)
        np.testing.assert_allclose(
            (u / den).astype(float), m.panel(size) @ native, atol=1e-13, rtol=0
        )
        np.testing.assert_allclose(
            (t / den).astype(float), remote @ m.panel(size).T, atol=1e-13, rtol=0
        )
        margin = 18750 if size == 5 else 4500
        assert 2 * n * margin**2 > 21 * m.SCALE**2
        for (i, j), (cut, *w) in zip(m.PAIRS, run["scores"], strict=True):
            assert 0 <= min(w) <= max(w) <= m.SCALE
            assert min(u[i] @ w) > den * (cut + margin)
            assert max(u[j] @ w) < den * (cut - margin)
        for j, weights in enumerate(run["held"]):
            delta = u[j] @ np.array(weights).T - m.SCALE * t[[1, j + 8]].T
            assert max(abs(delta.ravel())) < den
        assert sorted(bank["missed"] for bank in run["banks"]) == list(range(8))
        for bank in run["banks"]:
            counts = np.array(bank["u_strings"])
            assert counts.min() >= 0 and counts.sum() == n
            j, p, width = m.read(counts, run["scores"], run["held"])
            assert j == bank["missed"] == bank["inferred"]
            mix = np.array(bank["weights"])
            assert min(mix) >= 0 and mix.sum() > 0
            law = (mix @ u[j] / (den * int(mix.sum()))).astype(float)
            assert max(abs(counts / n - law)) < 0.01
            observed = np.array(bank["t_hits"]) / n
            expected = (t[[1, j + 8]] @ mix / (den * int(mix.sum()))).astype(float)
            assert max(abs(observed - expected)) < 0.02
            np.testing.assert_allclose(p, bank["predicted"], atol=1e-12, rtol=0)
            np.testing.assert_allclose(width, bank["allowance"], atol=1e-12, rtol=0)
            assert np.all(abs(p - observed) < width)
            assert np.all(width < ([0.074, 0.026] if size == 5 else [0.116, 0.033]))
            assert max(abs(p - observed)) < 0.015
        first, second = run["banks"][:2]
        assert (
            first["predicted"][0] + first["allowance"][0]
            < second["predicted"][0] - second["allowance"][0]
        )


def test_shortest_prefix_and_identical_early_laws():
    # Vertex indices at age 0 followed by indices at age 1 plus the panel size.
    for size, bits, support in (
        (5, 2, [2, 4, 5, 6, 9]),
        (36, 4, [2, 3, 4, 18, 23, 26, 29, 50, 53, 54, 55, 58, 59, 63, 69, 70, 71]),
    ):
        u, t, den = exact(size)
        signed = (
            np.r_[u[0], -u[1]][support].reshape(len(support), 2**bits, -1).sum(axis=-1)
        )
        matrix = Matrix(signed.T.tolist())
        (v,) = matrix.nullspace()
        assert min(v) > 0 and matrix * v == Matrix.zeros(2**bits, 1)
        z = Matrix(np.r_[t[1], -t[1]][support].tolist())
        assert abs(2000 * v.dot(z)) > (45 if size == 5 else 120) * sum(v) * den
        # One more consecutive answer separates every pair. Verify after rounding.
        short = u.reshape(8, size, 2 ** (bits + 1), -1).sum(axis=-1)
        f = (short / den).astype(float)
        for i, j in m.PAIRS:
            cut, *w = m.split(f[i], f[j])
            assert min(short[i] @ w) > den * cut > max(short[j] @ w)
