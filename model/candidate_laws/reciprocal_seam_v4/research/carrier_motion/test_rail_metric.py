"""Independent polarizers, arbitrary private gain changes and masked signs."""

import json
from math import log

import numpy as np
import pytest

from . import rail_metric as m
from .flight import spectrum


def test_replay():
    assert json.loads(json.dumps(m.make())) == m.read("rail_metric")


def test_hidden_contacts_and_gains():
    rng = np.random.default_rng(555)
    for seed in range(5):
        raw, homes, _slots, S = m.acquire(seed)
        root = np.flatnonzero(homes == 0).item()
        H = S * rng.uniform(0.5, 2, (33, 1)) * rng.uniform(0.5, 2, (1, 33))
        H += rng.uniform(-3e-6, 3e-6, H.shape) * (H != 0)
        graph, local, path, code, key, _ = m.recover(H, root)
        assert sorted((int(homes[i]), int(homes[j])) for i, j in graph) == sorted(
            (a, b) for a, b, *_ in raw["edges"]
        )
        D = m.lengths(path, code, code[key]) @ np.array([1, m.C])
        expected = np.array(m.read("rail_metric")["resolved_squared"])
        np.testing.assert_allclose(D, expected[np.ix_(homes, homes)], atol=1e-12)
        hidden = local[graph[key]]
        broken = S.copy()
        broken[hidden, :] = 0
        broken[:, hidden] = 0
        with pytest.raises(ValueError):
            m.recover(broken, root)


def test_independent_eleven_analyzers():
    # Withhold analyzer 4 everywhere including the extra test contact.
    # Identify each ray using only the remaining analyzer counts.
    bank = spectrum()
    anchor = np.einsum("aij,bji->ab", bank, bank - bank.conj()).real
    data = m.read("rail_signals")
    for name, s in [("P", 1), ("Q", -1)]:
        trits = np.delete(np.array(data["panels"][name]["trits"]), 4, axis=1)
        n = trits[:, :, 1:].sum(axis=2)
        y = (trits[:, :, 1] - trits[:, :, 2]) / n
        err = np.sqrt(2 * log(440 / 0.0005) / n) + 1e-10
        ok = (abs(y[:, None] - np.delete(anchor, 4, axis=1)[None]) <= err[:, None]).all(
            axis=2
        )
        assert np.all(ok.sum(axis=1) == 1)
        steps = anchor[ok.argmax(axis=1)] * s / 2
        points = np.zeros((11, 12))
        for v, (a, b, *_) in zip(steps, data["edges"], strict=True):
            points[b] = points[a] + v
        D = ((points[:, None] - points[None, :]) ** 2).sum(axis=2)
        np.testing.assert_allclose(
            D, m.read("rail_metric")["resolved_squared"], atol=2e-13
        )


def test_grammar_and_ambiguity():
    rows = m.read("strand_chart")["cases"]["second"]["rows"]
    palette = {(3, 1, 10), (0, 2, 8)}
    rotations = {x[i:] + x[:i] for x in palette for i in range(3)}
    assert all(tuple(row[4:]) in rotations for row in rows)
    q = m.read("rail_metric")
    V = np.array(q["alternatives"])
    assert V.shape == (3, 11, 11, 2)
    mask = np.any(np.ptp(V, axis=0) > 0, axis=2)
    assert not mask[0].any() and mask.sum() == 8
    for table in V:
        D = table @ np.array([1, m.C])
        g = (D[:, 0, None] + D[None, 0, :] - D) / 2
        eig = np.linalg.eigvalsh(g)
        assert abs(eig[:-3]).max() < 1e-12 and eig[-3] > 0.1
