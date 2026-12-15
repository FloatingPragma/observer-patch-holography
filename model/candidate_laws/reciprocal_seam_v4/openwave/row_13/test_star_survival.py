"""A fixed five-visit peak comparison on the original alternating quartet."""

from itertools import combinations
import json
from math import cos, pi, sqrt

import numpy as np
from scipy.sparse import csr_matrix

from ..row_04 import star_gap as star


def alternating(s):
    # One signed vector for each charge layout. Check exact closure under
    # the electric diagonal and each exchange before taking exponentials.
    labels = {}
    order = []
    signs = []
    for w in s.words:
        c = [a for a in w if a in (1, 2, 3)]
        signs.append((-1) ** sum(i > j for i, j in combinations(c, 2)) / sqrt(6))
        key = tuple(min(a, 1) if a != 5 else 5 for a in w)
        order.append(labels.setdefault(key, len(labels)))
    assert len(labels) == 280
    v = csr_matrix((signs, (np.arange(len(order)), order)))
    np.testing.assert_allclose((v.T @ v).toarray(), np.eye(280), atol=1e-12)
    split = np.array(list(star.classify(s)))[:, 1]
    hits = np.diag((v.T @ v.multiply(split[:, None])).toarray())
    assert np.max(abs(hits - hits.round())) < 1e-12
    g = np.eye(280)[:, hits > 0.5]
    assert g.shape == (280, 18)

    def compress(w):
        block = v.T @ w
        assert np.linalg.norm((v @ block - w).data) < 1e-10
        return block.toarray()

    field = compress(v.multiply(s.electric[:, None]))
    swaps = [compress(v[dest, :]) for dest in s.swaps]
    h = [
        field + pi / 4 * sum(np.eye(280) - swaps[k] for k in layer)
        for layer in s.layers
    ]
    turns = []
    for price in h:
        d, a = np.linalg.eigh(price)
        assert d.min() > -1e-12 and d.max() < 8
        turns.append((a * np.exp(-1j * d)) @ a.T)
    return v, g, h, turns, split


def certify(a, level, margin):
    b = a - level * np.eye(len(a))
    r = np.linalg.cholesky(b - margin * np.eye(len(a)))
    assert np.linalg.norm(r @ r.conj().T - b + margin * np.eye(len(a)), np.inf) < 1e-10


def test_star_survival():
    _, _, s = star.q.source()
    v, g, h, turns, split = alternating(s)
    source = json.loads(star.OUT.read_bytes())
    assert source["layers"] == [list(row) for row in s.layers]
    bounds = [0.777701177, 0.599022206, 0.599007968, 0.681184245, 0.777662152]
    for j, cap in enumerate(bounds):
        a = g
        for t in turns[j:] + turns[:j]:
            a = t @ a
        small = g.T @ a
        gram = small.conj().T @ small
        certify(-gram, -cap - 1e-7, 1e-8)
        assert np.linalg.eigvalsh(gram)[-1] > cap - 1e-7
        assert (1 + sqrt(cap + 1e-7)) * 0.5 + 0.000025 < 0.941

    u = np.eye(280)
    prices = []
    for price, t in zip(h, turns, strict=True):
        prices.append(u.conj().T @ price @ u)
        u = t @ u
    left = g @ g.T
    right = u.conj().T @ left @ u
    a, b = 2.499999, 2.617241
    adjusted = prices[2] - a * left - b * right
    certify(adjusted, -2.9774, 0.00005)
    certify(prices[2] - 7 * (left + right), 1.858 - 7 * 1.88, 0.00005)

    # Independent trials on all 1680 words, including the compensated writes.
    ops = [star.q.contact(s, k) for k in range(7)]

    def report(x):
        z = v @ x
        assert abs(np.linalg.norm(z) - 1) < 1e-10
        out = []
        gap = [np.linalg.norm(z[split]) ** 2]
        for active, price in zip(s.layers, prices, strict=True):
            old = s.work(z, active)["total"] / 6
            assert abs(old - np.vdot(x, price @ x)) < 1e-10
            out.append(old)
            z = star.q.step(s, (z, z), active, ops)[0]
            gap.append(np.linalg.norm(z[split]) ** 2)
        assert np.linalg.norm(z - v @ (u @ x)) < 1e-10
        return np.asarray(out), np.asarray(gap)

    h0 = pi / 2 + 3 / 108
    launch = star.q.instrument(s)[0]
    ref, rates = report(v.T @ launch)
    assert abs(max(ref) - h0) < 1e-10
    assert abs(rates[3] - source["isolation_and_connected_split"][3][1]) < 1e-11
    assert abs(rates[-1] - 0.054635558) < 1e-8
    # The first condition alone costs less than the release.
    trial = g @ np.linalg.eigh(g.T @ sum(prices) @ g)[1][:, 0]
    cheap, gaps = report(trial)
    assert gaps[0] > 1 - 1e-10 and 0.145 < gaps[-1] < 0.147
    assert 1.273 < max(cheap) < 1.274
    # A nearly balanced low-cost release.
    out, gaps = report(np.linalg.eigh(adjusted)[1][:, 0])
    assert 0.8936 < min(gaps[0], gaps[-1]) <= max(gaps[0], gaps[-1]) < 0.8938
    assert 1.596 < max(out) < 1.5961
    # Equal probabilities at the ideal maximum.
    lhs, d, r = np.linalg.svd(g.T @ u @ g)
    y = g @ r[0].conj() + u.conj().T @ g @ lhs[:, 0]
    peak, gaps = report(y / sqrt(2 + 2 * d[0]))
    assert max(abs(gaps[[0, -1]] - (1 + d[0]) / 2)) < 1e-11
    assert min(gaps[0], gaps[-1]) > 0.9409 and 1.886 < max(peak) < 1.887

    c = cos(pi / 2**18)
    assert 7 * 9 / 108 + pi < 8
    assert 2 * sqrt(2 * (1 - c)) < 0.000025 and 8 * (1 - c * c) < 1e-8
    assert 0.8936 - 0.000035 - 0.000025 > 0.893
    assert 1.5961 + 8 * 0.000035 + 1e-8 + 2 * 0.00012 < h0
    assert a * 0.895 + b * (0.895 - 0.000025) - 2.9774 - 1e-8 - 2 * 0.00012 > h0 + 0.003
    assert 1.858 - 7 * 0.000025 - 1e-8 - 2 * 0.00012 > h0 + 0.25
