"""Generalized kick curvature, independent sparse summation and phase controls."""

from itertools import product
import json

import numpy as np
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.body import (
    measure as b,
    operators as o,
)

RECEIPT = json.loads((b.HERE / "readings.json").read_text())


def test_support_and_paths():
    positions, edges, n = o.chart()
    adj = [set() for _ in positions]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    for i, j in edges:
        assert not adj[i] & adj[j]
    # Bipartite graph and no pair with two common neighbours implies girth >= 6.
    sites, _, _ = o.k.inventory()
    full = sites + tuple(
        sorted({v for x in sites for v in o.k.neighbours(x)} - set(sites))
    )
    assert all(full[i][0] % 3 != full[j][0] % 3 for i, j in edges)
    assert all(len(adj[i] & adj[j]) <= 1 for i in range(len(adj)) for j in range(i))
    words, _ = o.m.price.component()
    start = [w + (o.k.UPPER,) * n for w in words]
    bank = set(start)

    def neighbours(word):
        for i, j in edges:
            if word[i] != word[j]:
                a = list(word)
                a[i], a[j] = a[j], a[i]
                yield tuple(a), positions[i] + positions[j] - 3

    for word in start:
        bank.update(v for v, x in neighbours(word))
    ids = {w: i for i, w in enumerate(sorted(bank))}
    coords = []
    for w, i in ids.items():
        for v, x in neighbours(w):
            coords.append((i, i, 1, x))
            if v in ids:
                coords.append((ids[v], i, -1, -x))
    i, j, u, v = np.array(coords).T
    h, y = [csr_matrix((a, (i, j)), shape=(len(bank), len(bank))) for a in (u, v)]
    g = np.zeros((len(bank), 3), dtype=np.int64)
    for w in start:
        g[ids[w], o.m.band.label(w)] = 1

    # Direct sparse products, with 2H and 8Y throughout.
    def bracket(a, c):
        z = a @ g
        return 2 * z.T @ (c @ z) - z.T @ (a @ (c @ g)) - (c @ g).T @ (a @ z)

    numbers = np.array(RECEIPT["local"]["raw"])
    np.testing.assert_array_equal(bracket(h, y), numbers[3])
    np.testing.assert_array_equal(bracket(y, h), numbers[4])
    energy = numbers[4] / (128 * 30)
    assert np.all(
        np.diag(energy) + abs(energy - np.diag(np.diag(energy))).sum(axis=1) < 0
    )


def test_equal_translation_and_lower_recoil():
    raw = np.array(RECEIPT["local"]["raw"])
    np.testing.assert_array_equal(raw[0], 0)
    np.testing.assert_array_equal(raw[1], -raw[2])
    np.testing.assert_array_equal(
        raw[1] / 240, [[0, 0.25, 0], [0.25, 0, -0.25], [0, -0.25, 0]]
    )
    for i, line in enumerate(RECEIPT["local"]["lines"]):
        expected = (
            b.GROUND * (i - 1) * np.array([[0, 0, 0], [0, 1, -1], [0, -1, 1]]) / 4
        )
        o.m.band.close(line["stock_mobility"], expected)
        assert line["energy_mobility"] < 0
    assert 0 < b.SHARE < 1 / 12
    for row in RECEIPT["rows"]:
        assert row["inertia_response"] > 0
        assert row["both_low_inward"] > 0 > row["weighted_centroid_inward"]
        assert row["lower_sum_inward"] == -row["colour_sum_inward"]
        assert row["counterweight_inward"] == -row["weighted_centroid_inward"]


def test_terminal_phase_and_stop():
    rng = np.random.default_rng(312)
    T = 188
    n = np.arange(T + 1)[:, None]
    X = rng.normal(size=(5, 16, 16)) * 5e-6
    raw = rng.normal(size=(2, T + 1, 15, 1, 1)) * 0.0004
    base, slope = b.drift(X, T, raw)
    # Cross the two signed amplitudes directly and read on a rotated quadrature.
    theta = 0.69
    test = np.zeros_like(base.real)
    for i, j, s, t in product(range(2), range(2), (-1, 1), (-1, 1)):
        u = b.d.orders(i)
        v = b.d.orders(j)
        angle = (
            2 * ((T - n) * s * (u[1] @ X @ v[0]) + T * t * (u[0] @ X @ v[1]))
            + theta * t
        )
        x, y = raw[:, :, :, 0, 0].reshape(2, T + 1, 5, 3)[:, :, :, 1 + j - i]
        factor = np.exp(-1j * angle - 16 * s * t * (x - 1j * y))
        test[:, j] += (
            b.F**2 / 4 * (b.d.window((T - n) * b.d.C / 64) * factor.imag).sum(axis=0)
        )
    o.m.band.close(test, (slope * np.exp(1j * theta)).real)
    _, _, delta = b.stop(base, slope)

    def stopped(e):
        z = base + e * slope
        return ((z[:, 1] - z[:, 0]) * np.exp(-1j * np.angle(z.sum(axis=1)))).real

    eps = 1e-4
    np.testing.assert_allclose(
        (stopped(eps) - stopped(-eps)) / (2 * eps), delta, atol=1e-10, rtol=0
    )
