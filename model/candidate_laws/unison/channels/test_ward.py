"""Independent finite checks of edge signs, two-block sampling and saved reports."""

import json

import numpy as np

from . import ward


def test_oriented_edge_and_noiseless_time():
    log = ward.reader.read(0)[0]
    edges, area = ward.memory.chart(log)[:2]
    k, V, _ = ward.conditioning.modes(log)
    f, g = (V[:, [0, -1]] / np.sqrt(area[:, None])).T
    weight = f * g / (area @ ((f * g) ** 2))
    direct = sum(
        (weight[u] - weight[v]) * (f[u] * g[v] - f[v] * g[u]) for u, v in edges
    )
    edge = ward.flux(edges, area, f[:, None], g[:, None])
    np.testing.assert_allclose(edge, direct, atol=1e-12)
    np.testing.assert_allclose(edge, k[0] - k[-1], atol=1e-12)
    theta = 2 * np.arcsin(ward.H * np.sqrt(k[[0, -1]]) / 2)
    a, b = np.cos(theta[:, None] * np.arange(8))
    t, s = ward.currents(a[None, :, None], b[None, :, None], edge)
    np.testing.assert_allclose(t, ward.H**2 * s, atol=1e-12)
    assert np.max(abs(t + ward.H**2 * s)) > 0.1


def test_distinct_pairs_and_deletions():
    raw = np.arange(48.0).reshape(4, 4, 3)
    raw[np.arange(4), np.arange(4)] = np.nan
    for row, omit in zip(ward.estimates(raw), (None, 0, 1, 2, 3)):
        keep = [i for i in range(4) if i != omit]
        pairs = [raw[i, j] for i in keep for j in keep if i != j]
        np.testing.assert_allclose(row, np.mean(pairs, axis=0))


def test_same_receipts_and_replay():
    saved = json.loads(ward.OUTPUT.read_text())
    reference = json.loads((ward.OUTPUT.parents[1] / "spectral.json").read_text())
    actual = ward.run()
    assert actual["inputs"] == saved["inputs"]
    for row, prior in zip(actual["inputs"], reference["inputs"], strict=True):
        assert {key: row[key] for key in prior} == prior
        assert row["receipt"]["active_sha256"] == row["peer"]["active_sha256"]
    assert actual["blocks"] == 47 and actual["modes"] == [116, 305]
    assert actual["edge_error"] < 1e-10
    for x, y in zip(
        actual["by_lag"] + [actual["equal_weight"]],
        saved["by_lag"] + [saved["equal_weight"]],
        strict=True,
    ):
        assert x.get("lag") == y.get("lag")
        for key in ("time", "predicted", "residual", "reversed_residual"):
            for stat in ("value", "se"):
                np.testing.assert_allclose(x[key][stat], y[key][stat], atol=1e-9)
