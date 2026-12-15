"""Replay the label readings and try to repair stationarity at both ends."""

import json

import numpy as np

from . import end_volume as e


def tables(side):
    rows = json.loads(e.OUT.read_bytes())["readings"][side]
    return e.decode(np.array(rows) / e.UNIT)


def test_direct_replay_and_neutral_symmetry():
    assert e.receipt() == json.loads(e.OUT.read_bytes())
    for r, side in enumerate("NP", 1):
        g, x, _ = e.colour_edge.launch(side)
        for i, end in enumerate((0, 9)):

            def effect(label):
                block = x[g.data[0][:, end] == label].reshape(-1, 2)
                return block.conj().T @ block

            np.testing.assert_allclose(effect(4), r * effect(0), atol=1e-12, rtol=0)
            m, t = tables(side)
            for j, label in enumerate((5, 1)):
                z, a, b = t[i, j]
                expected = np.array(
                    [[m[i, j] + z, a - 1j * b], [a + 1j * b, m[i, j] - z]]
                )
                np.testing.assert_allclose(effect(label), expected, atol=2e-9, rtol=0)


def test_one_common_charge_preserving_preparation():
    m, t = tables("P")
    axis = e.charge_path(t)
    change = t @ axis
    np.testing.assert_allclose(change @ [-3, 1], 0, atol=1e-14)
    np.testing.assert_allclose(change[:, 0], [0.00314776, 0.01408237], atol=1e-8)
    g = e.slope(m, 2)
    np.testing.assert_allclose(g @ [1, 3], [-2.233842, -3.842609], atol=1e-6)
    for a, row in enumerate(change):

        def entropy(s):
            low, c = m[a] + s * row
            z = (1 - low - c) / 3
            p = np.array([z, 2 * z, low, c / 3, c / 3, c / 3])
            return -p @ np.log(p)

        assert abs((entropy(1e-4) - entropy(-1e-4)) / 2e-4 - g[a] @ row) < 1e-9


def test_errors_and_second_reference():
    m, t = tables("P")
    eps = 2e-5
    sigma = np.linalg.svd(t, compute_uv=False)[:, 1] - 2 * np.sqrt(6) * eps
    assert sigma[0] > 0.00377 and sigma[1] > 0.0476
    end_error = (1 + 2 * np.sqrt(3)) * eps
    assert m[0, 0] + np.linalg.norm(t[0, 0]) + end_error < 0.014
    assert m[1, 0] - np.linalg.norm(t[1, 0]) - end_error > 0.049
    g = e.slope(m, 2)
    d = g[0] - g[1]
    assert (d @ [1, 3] - 8 * 130 * eps) / (np.sqrt(10) * sum(1 / sigma)) > 0.0017
    other = e.slope(m + 0.5 * t[:, :, 0], 2)
    assert 0.2502 < np.linalg.det([d, other[0] - other[1]]) < 0.2504


def test_held_ratio_and_constructive_fit():
    mn, tn = tables("N")
    assert np.linalg.svd(tn, compute_uv=False)[:, -1].min() > 0.011
    gn = e.slope(mn, 1)
    np.testing.assert_allclose(gn[0], gn[1], atol=1e-8)
    gp = e.slope(tables("P")[0], 2)
    v = gp[0] - gp[1]
    ratio = ((gn[0] - gp[1]) @ [1, -1]) / (v @ [1, -1])
    assert 0.16170 < ratio < 0.16171
    ap = v - gp[1]
    an = (1 + ratio) * v - gn[0]
    k = ap[1] - an[1]
    area = np.array([4 * k, -2 * k, *ap])
    volume = np.array([0, 0, *v])
    for r, lam, goal in ((1, [1 + ratio, 1 + ratio], gn), (2, [2, 1], gp)):

        def project(w):
            return w[2:] - (w[0] + r * w[1]) / (1 + r)

        fit = np.array(lam)[:, None] * project(volume) - project(area)
        np.testing.assert_allclose(fit, goal, atol=1e-8)
