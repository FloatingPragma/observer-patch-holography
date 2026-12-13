"""Intertwine all ten registered inventories, then check private and spatial signals."""

from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import tagged as t


def test_every_inventory():
    edges = [(0, 1), (2, 3), (1, 2), (3, 4)]
    space = t.b.Space(0, 4)
    vv = t.code()
    n = space.size * 4
    # Keep the distinct registered inventories independent, then assemble
    # the direct sum to allow a coherent equal-charge colour source.
    embeds = []
    layers = []
    for a, b, c in combinations_with_replacement((1, 2, 3), 3):
        sector = Sector(edges, dict(enumerate([a, 5, b, c, 0])), [1, -1, -2, 0])
        assert sector.exterior == (0,) * 5
        q = np.zeros((len(sector.words), 3 * n))
        for j, word in enumerate(sector.words):
            pos = np.flatnonzero(word)
            signed = 4 * int(t.b.indices(pos)) + list(pos).index(word.index(5))
            colour = tuple(i - 1 for i in word if 0 < i < 4)
            q[j, signed * 3 : signed * 3 + 3] = vv[t.TRIPLES.index(colour)]
        embeds.append(q)
        layers.append([expm(-1j * sector._generator(order)) for order in sector.layers])
    assert sum(map(len, embeds)) == 540
    q = np.vstack(embeds)
    np.testing.assert_allclose(q.T @ q, np.eye(3 * n), rtol=0, atol=1e-14)
    plans = t.b.layers_for(space, [[0, 2], [1, 3]])
    phase = np.exp(-1j * space.cost / 108)
    reduced = np.eye(n, dtype=complex).reshape(space.size, 4, -1)
    direct = embeds
    for j in [0, 1] * 3:
        t.b.step(reduced, plans[j], phase, 1)
        direct = [u[j] @ r for r, u in zip(direct, layers, strict=True)]
        expected = q @ np.kron(reduced.reshape(n, n), np.eye(3))
        np.testing.assert_allclose(np.vstack(direct), expected, atol=3e-14, rtol=0)


def test_independent_share_and_phase():
    v = t.code()
    for k in range(3):
        for i, (x, y, z) in enumerate(t.TRIPLES):
            assert bool(v[i, k]) == (z == (k - x - y) % 3)
    # Tracing any one positive destroys every distinction between the three
    # sharp messages, including phases in the remaining pair.
    result = t.checks()
    pairs = np.array(result["two_report_numerator"]) / 9
    np.testing.assert_allclose(
        np.linalg.eigvalsh(pairs), [0] * 6 + [1 / 3] * 3, atol=1e-14
    )
    rng = np.random.default_rng(3)
    for _ in range(5):
        coeff = rng.normal(size=3) + 1j * rng.normal(size=3)
        coeff /= np.linalg.norm(coeff)
        triple = (v @ coeff).reshape(3, 3, 3)
        for swap in [(0, 1), (0, 2)]:
            np.testing.assert_array_equal(triple, triple.swapaxes(*swap))
    for j in range(3):
        x = np.exp(2j * np.pi * j * np.arange(3) / 3) / np.sqrt(3)
        np.testing.assert_allclose(v @ x, np.kron(x, np.kron(x, x)), rtol=0, atol=1e-14)


def test_spatial_and_joint_gates():
    for length in range(1, 58):
        d = np.eye(length) - np.eye(length, k=-1)
        assert np.linalg.eigvalsh(d.T @ d / 2)[0] >= 1 / (length * (length + 1)) - 1e-13
    y = np.array(list(combinations(range(-10, 11), 4))).T
    y = y[:, y[3] - y[0] < 7]
    neg, forward, outside = t.gates(y)
    for j, word in enumerate(y.T):
        for k in range(4):
            q = np.ones(4)
            q[k] = -3
            core = q[abs(word - word.mean()) <= 1].sum() < 0
            assert core == neg[j, k, 0]
            for i, sign in enumerate((1, -1)):
                test = core and sign * word[k] >= 2 and sign * np.mean(word[q > 0]) >= 2
                assert forward[j, k, i] == test
                assert outside[j, k, i] == (test and max(sign * word[q > 0]) > 6)


def test_receipt():
    doc = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
    t.b.check(t.run(), doc)
    assert np.array(doc["retained_missing"])[:, 1].min() > 0.0186
    assert min(doc["age"]) > 0.1774
    assert max(doc["marked_equal_age"]) > 0.4972
