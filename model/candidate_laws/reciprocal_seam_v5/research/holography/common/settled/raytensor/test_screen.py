"""One accepted offer must have one mark on every overlap."""

import json

import numpy as np

from . import screen as h


def test_equal_marginals_and_all_quadratics():
    rows = np.asarray(json.loads(h.SITES.read_text()))
    y, a, k = h.check(rows)
    v, w, _ = h.panel.design()
    assert k.min() > 0 and 0 < len(a) <= 60
    joint = a[:, None] * k * w
    np.testing.assert_allclose(joint.sum(axis=0), w, atol=2e-14, rtol=0)
    np.testing.assert_allclose(joint.sum(axis=1), a, atol=2e-14, rtol=0)
    b = h.ticket(y)
    # A disclosed mark in each ball can come from every hidden program.
    assert (b.T @ joint > 0).all()
    for i, j in h.pairs.IJ:
        f = int(i == j) / 6 - v[:, i] * v[:, j]
        c = h.CENTRES
        fc = int(i == j) / 6 - c[:, i] * c[:, j]
        expected = 4 / 35 * np.sqrt(1 - h.RADIUS**2) * h.RADIUS**4 * c[:, 3] * fc
        np.testing.assert_allclose(b.T @ (joint @ f), expected, rtol=0, atol=3e-16)
    uncentred = b.T @ (joint @ np.ones(len(w)))
    # A spatially constant activation is outside the theorem's domain.
    assert (uncentred > 0).all()
    assert (
        abs(uncentred[0] - 16 / 5 * np.sqrt(1 - h.RADIUS[0] ** 2) * h.RADIUS[0] ** 4)
        > 1e-6
    )


def test_moving_ball_threshold_and_inclusion():
    y, a, _ = h.check(np.asarray(json.loads(h.SITES.read_text())))
    c, r = h.CENTRES, h.RADIUS
    m = r / (c[:, 3] + np.sqrt(c[:, 3] ** 2 - r**2))
    peak = c.copy()
    peak[:, 3] -= r * m
    peak /= np.sqrt(1 - r**2)[:, None]
    np.testing.assert_allclose(np.linalg.norm(peak, axis=1), 1, atol=1e-14, rtol=0)
    np.testing.assert_allclose(
        h.ticket(peak).diagonal(), 3 * np.pi * m, atol=2e-13, rtol=0
    )
    b = h.ticket(y)
    assert np.all(b[:, 2:4] <= b[:, 1, None])
    assert np.all(b[:, 0, None] * b[:, 1:] == 0)
    # Geometric intersection and each relative complement have positive probability.
    x, z = b[:, 1], b[:, 4]
    assert 0 < a @ np.minimum(x, z) < min(a @ x, a @ z)


def test_shared_journal_and_two_units():
    saved = json.loads((h.HERE / "screen.json").read_text())
    h.experiment.replay(h.run(), saved)
    y, a, _ = h.check(np.asarray(json.loads(h.SITES.read_text())))
    f = h.panel.settings()[-1]
    for key in ("ray", "mixture", "shuffle"):
        game = saved[key]
        assert len(game["misses"]) == len(a) and min(game["misses"]) > 0
        for record, gates in zip(game["journal"], h.journal_tickets(y), strict=True):
            edges = np.unique(np.r_[gates, 0, 1])
            # Membership is determined before any activation, including the common wait.
            for (ids, entry), high in zip(record, edges[1:], strict=True):
                assert ids == np.flatnonzero(gates >= high).tolist()
                if ids:
                    assert all(i - 5 in ids for i in ids if i >= 5)
                    assert all(1 in ids for i in ids if i in (2, 3))
                    assert np.asarray(entry).min() > 0
        obs, width = h.infer(game, y, a, f).T
        target = h.forecast(f, key == "mixture", key == "shuffle")
        assert (np.abs(obs - target) < width).all()
        if key == "ray":
            assert obs[0] - width[0] > obs[5] + width[5] > 0
            assert obs[1] + width[1] < obs[6] - width[6] < 0
        if key == "mixture":
            assert obs[1] - width[1] > 0
    assert 60 * np.exp(-h.TIME) < 2e-11
