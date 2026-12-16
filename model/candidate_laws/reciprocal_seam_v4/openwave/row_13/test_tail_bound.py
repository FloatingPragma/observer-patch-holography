"""Check the six-dimensional synthesis and apply K directly after the opening."""

import json

import numpy as np
from scipy.linalg import expm, null_space

from . import tail_bound as b

rec = json.loads(b.OUT.read_text())
prior = json.loads(b.p.OUT.read_text())


def test_bands_and_matrices():
    replay = b.report()
    for side, limit in (("N", 0.020), ("P", 0.045)):
        row = rec[side].copy()
        x = replay[side].pop("joint_contrast_1e9")
        y = row.pop("joint_contrast_1e9")
        np.testing.assert_allclose(x, y, atol=2, rtol=0)
        assert replay[side] == row
        a, f, u, v = np.array(y) / 1e9
        h = (a + f) / 2
        assert h - np.hypot((a - f) / 2, np.hypot(u - h, v - h)) > limit + 0.0004
        assert row["support"][2][1] < 140 < row["support"][3][0]
        assert sum({"C": 1, "L": -3}[q] for q in row["order"][:3]) == -1
        c = row["coefficients"]
        G = b.gram(prior[side]["input_real_imag"], prior["unit"], c)
        A = np.linalg.cholesky(G).conj().T

        def extend(x):
            return np.column_stack([x, null_space(x.conj().T)])

        V = extend(A[:, 2:]) @ np.linalg.inv(extend(A[:, :4]))
        np.testing.assert_allclose(V.conj().T @ V, np.eye(6), atol=1e-12, rtol=0)
        E = A[:, :2]
        Y = np.vstack(
            [w * np.linalg.matrix_power(V, -i) @ E for i, w in enumerate(c)]
        ) / np.linalg.norm(c)
        for j, entry in enumerate(prior[side]["input_real_imag"], 1):
            h = np.array(entry) @ [1, 1j] / prior["unit"]
            np.testing.assert_allclose(
                Y[6 * j :].conj().T @ Y[: -6 * j], h, atol=1e-12, rtol=0
            )
    assert replay["phase_bands_sha256"] == rec["phase_bands_sha256"]


def test_charged_factor_cancels():
    _, slots = b.p.old.chart()
    for side in "NP":
        row = rec[side]
        lag = 0
        for jump, sites in zip(row["jumps"][:-1], row["sites"][:-1], strict=True):
            if jump == 0:
                continue
            weights = row["triangle_weights_1e10"][lag]
            lag += 1
            grid = np.arange(sites[0] - 27, sites[-1] + 28)
            assert grid[0] > 0 and grid[-1] < 455
            v = np.zeros(len(grid), complex)
            v[np.array(sites) - grid[0]] = np.sqrt(np.array(weights) / 1e10)
            sweep = np.eye(len(grid))
            for t in range(1, 8):
                h = np.diag(-jump * grid / 108)
                for i in np.flatnonzero(slots[grid[:-1]] == t):
                    h[i : i + 2, i : i + 2] += np.pi / 4 * np.array([[1, -1], [-1, 1]])
                sweep = expm(-1j * h) @ sweep
            u = np.linalg.matrix_power(sweep, lag) @ v
            assert abs(np.vdot(v, u)) < 2e-10


def test_direct_opened_guide():
    _, slots = b.p.old.chart()
    for m, side, path in [(1, "N", b.p.pair.N_PHASE), (2, "P", b.p.pair.P_PHASE)]:
        data, lines = b.p.pair.lines(side, json.loads(path.read_bytes()))
        g, _ = b.p.pair.t.f.panel(side)
        # Keep site 445 and sum all K terms, including the exchanged U.
        words = data[0]
        w = np.unique(
            np.concatenate([np.insert(words, j, 0, axis=1) for j in range(11)]), axis=0
        )
        stride = 6 ** np.arange(10, -1, -1, dtype=np.int64)
        codes = w @ stride
        fields = np.cumsum(np.array(b.p.pair.t.m.Q)[w], axis=1) - 3 * (m - 1)
        initial = np.zeros((len(w), 5, 2), complex)
        initial[codes.searchsorted(words @ stride[1:])] = lines
        v = initial.copy()
        turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in g.signs]
        for t in range(1, 8):
            v *= np.exp(-1j * ((fields**2).sum(1) - 9 * (m - 1)) / 108)[:, None, None]
            for i in np.flatnonzero(slots[-10:] == t):
                b.p.pair.t.m.gate(i, (w, stride, codes, fields), turns)(v)
        z = -m * initial
        for i in range(11):
            for j in range(11):
                ids = np.flatnonzero((w[:, i] == 4) & (w[:, j] == 0))
                dst = codes.searchsorted(codes[ids] + 4 * (stride[j] - stride[i]))
                z[dst] += initial[ids]
        d = z.reshape(-1, 2).conj().T @ v.reshape(-1, 2)
        np.testing.assert_allclose(
            (d.conj().T - d) / (2j), b.contrast(side, slots), atol=1e-10, rtol=0
        )
