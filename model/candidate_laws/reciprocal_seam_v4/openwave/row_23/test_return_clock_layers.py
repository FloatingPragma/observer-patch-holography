"""Word detector with independently chosen coins and a finite spectral cross-check."""

import json

import numpy as np
from scipy.linalg import schur

from . import return_clock_layers as r

n = r.lc.n


def test_word_rates():
    a, d = [n.ID[n.WORDS.index(tuple(map(int, s)))] for s in ("000444", "004044")]
    cube = [t @ t @ t for t in n.T]
    assert np.array_equal(cube, n.T.conj().transpose(0, 2, 1))
    # Rows select individual terminal words AFTER applying inverse turns.
    trials, tests = [], []
    for arms in ((d, a), (a, d)):
        for x, j in zip(arms, (3, 1), strict=True):
            trials.append(n.T[j] @ n.T[j] @ n.T[2] @ x)
            tests.append(x @ cube[2] @ cube[j] @ cube[j])
    trials = np.column_stack(trials)
    saved = json.loads(r.OUT.read_text())
    assert r.report() == saved
    for row in saved["returns"]:
        counts = abs(np.stack(tests) @ trials) ** 2
        obs = counts.reshape(2, 2, 2, 2).mean(axis=(1, 3))
        np.testing.assert_allclose(obs, row["rates"], atol=1e-14, rtol=0)
        if row["sweeps"] == 0:
            # Reusing the launch coin at reception would report unit diagonal.
            np.testing.assert_array_equal(counts.diagonal(), np.ones(4))
        for j in (1, 3, 0, 2, 4):
            trials = n.T[j] @ trials
    assert [row["contrast"] for row in saved["returns"]] == [1, 0, -1 / 16, 25 / 128]


def test_spectral_cross_check():
    saved = json.loads(r.OUT.read_text())
    t, u = schur(n.F, output="complex")
    vals = t.diagonal()
    cos = np.outer(vals, vals.conj()).real
    d = r.lc.prepare(1) - r.lc.prepare(-1)
    weights = abs(u.conj().T @ d @ u) ** 2
    visible = np.sort(cos[weights > 1e-10])
    assert (
        1 + np.count_nonzero(np.diff(visible) > 1e-7) == saved["visible_cosines"] == 71
    )
    assert saved["weights_at_cosine"] == {"-1": "1/120", "0": "25/1512", "1": "0"}
    for c, expected in ((-1, 1 / 120), (0, 25 / 1512), (1, 0)):
        assert abs(weights[abs(cos - c) < 1e-7].sum() - expected) < 1e-12
    assert (
        abs(2 * ((cos**2 * weights).sum() - (cos * weights).sum() ** 2) - 15 / 16)
        < 1e-12
    )
