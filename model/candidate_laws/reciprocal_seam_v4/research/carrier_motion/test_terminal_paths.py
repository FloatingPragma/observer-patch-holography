"""Independent 120-word exponentials, restored monitoring and terminal classes."""

import json
from collections import defaultdict

import numpy as np
from flint import ctx

from . import terminal_paths as app
from .test_motion import same, saved


def test_receipt():
    same(json.loads(json.dumps(app.make())), saved("terminal_paths"))


def test_mixed_unknown_and_marks():
    # Include complex coherences and a correlation of weak and colour order.
    s, w, event, _ = app.law.apparatus()
    U = app.law.unitary(s)
    x = np.zeros((120, 2), complex)
    x[event == app.law.ZERO] = [[1, 1j], [2j, 1], [1, 0], [-1j, 2]]
    x /= np.linalg.norm(x)
    rho = x @ x.conj().T
    readings = {d: [] for d in (0, 4)}
    for _ in range(5):
        rho = U @ rho @ U.conj().T
        rho[event[:, None] != event] = 0
        for d, values in readings.items():
            values.append(rho.diagonal()[w[:, d] == 4].real.sum())
    weights = defaultdict(float)
    for v in x.T:
        g = np.linalg.norm(v)
        h, p = app.law.monitored(U, event, v / g, [1, 1, 1])
        for j, y in zip(h, p, strict=True):
            weights[tuple(j)] += g * g * y
    with ctx.workprec(150):
        _, bins, blocks = app.transfers(s, w, event)
        leaves = app.propagate(blocks)
        assert set(leaves) == set(weights)
        F = np.array(
            [[float(c) for c in app.weak(app.adj(t) * t)] for t in leaves.values()]
        )
        for d, y in readings.items():
            G = np.array(
                [[float(c) for c in row] for row in app.probes(blocks, bins, w, d)]
            )
            for start in (0, 2):
                ids = [0, *range(start + 1, start + 4)]
                fitted = F @ np.linalg.solve(G[ids], np.r_[1, y[start : start + 3]])
                np.testing.assert_allclose(
                    fitted, [weights[h] for h in leaves], rtol=0, atol=1e-14
                )
            fresh = abs(np.linalg.matrix_power(U, 3) @ x) ** 2
            assert abs(fresh[w[:, d] == 4].sum() - y[2]) > 1e-4


def test_conditional_classes():
    s, w, event, x = app.law.apparatus()
    U = app.law.unitary(s)
    h, p = app.law.monitored(U, event, x, [1, 1, 1])
    # Recompute the entire conditional transfer for every order by direct
    # multiplication. Check proportionality within the symbolic classes.
    bins = np.stack([np.flatnonzero(event == t) for t in range(30)])
    transfers = np.eye(4)
    for a, b in zip(h.T[:-1], h.T[1:], strict=True):
        transfers = U[bins[b, :, None], bins[a, None, :]] @ transfers
    rays = transfers.reshape(len(h), -1)
    pivot = np.abs(rays).argmax(axis=1)
    normalized = rays / rays[np.arange(len(h)), pivot, None]
    classes = {}
    for i, path in enumerate(h):
        rep = classes.setdefault(app.signature(path), i)
        # Use the representative's pivot even at equal magnitudes.
        np.testing.assert_allclose(
            rays[i] / rays[i, pivot[rep]], normalized[rep], rtol=0, atol=5e-13
        )
    proof = saved("terminal_paths")["conditional"]
    assert len(classes) == proof["distinct"] == 532
    z = np.zeros((120, len(h)), complex)
    z[bins[h[:, -1]], np.arange(len(h))[:, None]] = (
        transfers @ x[bins[app.law.ZERO]]
    ) / np.sqrt(p[:, None])
    z = np.linalg.matrix_power(U, 6) @ z
    for home, d in app.HOMES.items():
        vals = np.stack([(abs(z[w[:, d] == c]) ** 2).sum(0) for c in [1, 2]], axis=1)
        precise = vals[list(classes.values())]
        distances = abs(precise[:, None] - precise).max(2)
        np.fill_diagonal(distances, 2)
        assert distances.min() > proof["local"][home]["gap_grid_lower"] / app.SCALE
        # Remove the second colour question and exact alternatives remain
        # at the scale of the two-colour discrimination test.
        assert np.diff(np.sort(precise[:, 0])).min() < 1e-14
        for item in proof["local"][home]["held"].values():
            path = tuple(
                [app.law.name(k) for k in range(30)].index(n) for n in item["path"]
            )
            assert tuple(h[np.argmax((h == path).all(axis=1))]) == path
            gap = abs(vals - np.array(item["means_grid"]) / app.SCALE).max(1)
            assert tuple(h[gap.argmin()]) == path
            assert np.count_nonzero(gap < 1e-6) == 1
