"""Check one-sweep factorization and both disturbed and independent comparisons."""

import json
from pathlib import Path

import numpy as np

from . import recorded_groups as r

ERR = 10_000


def test_compressed_product():
    g = r.s.Guide()
    tags, a = r.apparatus(g)
    for i in (1, 3):
        leak = (g.signs[i] + 0.5 * np.eye(5)) @ a
        assert abs(a @ leak) < 1e-12
        for j in (i - 1, i + 1):
            assert np.linalg.norm((g.signs[j] + np.eye(5)) @ leak) < 1e-12
        assert abs(abs((1 - 1j) / 2 - (1 + 1j) / 4) ** 2 - 0.625) < 1e-12
    gates = [g.layer(layer) for layer in r.s.LAYERS]
    assert np.max(abs(g.data[-1])) <= 6
    assert 1 - r.s.G**2 / (2 * (r.s.G**2 + 1 / 36)) < 5 / 8
    assert (5 / 8) ** 10 < 0.0091
    largest = 0
    for rows in tags:
        x = np.zeros((1260, 5, 27), complex)
        x[rows, :, np.arange(27)] = a
        q = x.reshape(-1, 27)
        blocks = [q.T @ (gate @ q) for gate in gates]
        for block in blocks:
            assert np.linalg.svd(block, compute_uv=False)[-1] ** 2 > 0.5 - 1e-12
        # At least one interior boundary separates triples with unlike weak labels.
        labels = g.data[0][rows, :9].reshape(-1, 3, 3).max(axis=2)
        assert np.all(labels == labels[0])
        changes = np.flatnonzero(np.diff(labels[0]))
        assert len(changes) >= 1
        for k in changes:
            edge = 3 * k + 2
            (layer,) = [i for i, links in enumerate(r.s.LAYERS) if edge in links]
            assert np.linalg.norm(blocks[layer], ord=2) ** 2 <= 5 / 8 + 1e-12
        for j in range(4):
            # Compare uninterrupted flight to inserting the same tag after every layer.
            y = q
            z = np.eye(27)
            for i in range(j, j + 4):
                y = gates[i % 4] @ y
                z = blocks[i % 4] @ z
            assert np.linalg.norm(q.T @ y - z) < 1e-11
            largest = max(largest, np.linalg.norm(q.T @ y, ord=2) ** 2)
    assert abs(largest - 5 / 8) < 1e-12


def test_low_records():
    d = json.loads(Path(r.__file__).with_suffix(".json").read_text())
    r.verify(r.read(), d)
    for panel in d["trials"]:
        assert panel["initial"][0] > 34_000_000 + ERR
        assert min(panel["repeat"]) > 125_000_000 + ERR
        one, two = panel["stops"]
        assert one["same"][0] > 5_800_000 + ERR
        assert one["surplus"][0] > 3_600_000 + 2 * ERR
        assert one["split_excess"][0] > 1_390_000 + 2 * ERR
        assert max(z[1] for z in one["disturbed"]) < 80_000_000 - ERR
        assert max(z[1] for z in one["unrecorded"]) < 86_000_000 - ERR
        assert one["change"][0] < -20_000_000 - 2 * ERR
        assert one["change"][1] > 28_000_000 + 2 * ERR
        assert two["surplus"][0] < -3_200_000 - 2 * ERR
        assert two["split_excess"][0] < -90_000 - 2 * ERR
