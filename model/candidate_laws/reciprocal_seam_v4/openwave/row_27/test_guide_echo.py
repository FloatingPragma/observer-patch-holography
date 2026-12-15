"""Independent full-colour trials with both signs of a finite preparation."""

from itertools import product
import json

import numpy as np
import sympy as sp

from . import guide_echo as e


def records(k, t, r, c, s, phase):
    # Do not assume the occupied sector, propagation formula or the gain model.
    # Index the 3^7 words directly. Local basis labels in this test are 0,1,2.
    ids = np.arange(3**7).reshape((3,) * 7)
    idx = ids.transpose(2, 0, 1, 3, 4, 5, 6).reshape(3, -1)
    signal = np.indices(ids.shape)[r].ravel() == 2
    arms = np.zeros((ids.size, 7), complex)
    for h in range(7):
        word = [int(i == h) for i in range(7)]
        arms[ids[tuple(word)], h] = 1
    m = {e.B: 9, e.D: 6 if t == 5 else 10}[r]
    out = []
    for n in range(5, m + 9):
        if n == t:
            arms[idx[2]] = s * arms[idx[k - 1]]
            arms[idx[k - 1]] *= c
        if n == m:
            arms[signal] *= phase
        if n >= m:
            a, b = arms[idx[k - 1]], arms[idx[2]]
            xy = []
            for axis in [1, 1j]:
                plus = (a + axis.conjugate() * b) / np.sqrt(2)
                minus = (a - axis.conjugate() * b) / np.sqrt(2)
                other = arms[idx[2 - k]]
                eff = np.stack([v.conj().T @ v for v in (plus, minus, other)])
                np.testing.assert_allclose(eff.sum(axis=0), np.eye(7), atol=1e-13)
                xy.append(np.einsum("ij,aji->a", eff[0] - eff[1], e.CARDS))
            out.append(xy[0] + 1j * xy[1])
        for edge in ("BC", "CD BF", "DE AB", "DG")[n % 4].split():
            i, j = map("ABCDEFG".index, edge)
            arms = (arms + 1j * arms[ids.swapaxes(i, j).ravel()]) / (1 + 1j)
    return np.stack(out)


def test_finite_pulses():
    for t, r, k in product([5, 6], [e.B, e.D], [1, 2]):
        h = e.trace(t, r, k)
        for c, s in [(0, 1), (3 / 5, 4 / 5)]:
            z = sum(
                sign * phase * records(k, t, r, c, sign * s, phase)
                for sign, phase in product([-1, 1], repeat=2)
            ) / (8 * s)
            np.testing.assert_allclose(z, (1 - c) * h[:, 0] + c * h[:, 1], atol=3e-14)


def test_controls_and_response():
    assert e.receipt() == json.loads(e.OUT.read_text())
    for t, r in product([5, 6], [e.B, e.D]):
        h = [e.trace(t, r, k) for k in [1, 2]]
        lag = 1 if r == e.B else 3
        for z in h:
            assert not np.any(z[:4])
            assert np.all(z[4, 1, 0] != 0)
            assert np.all(z[4 : 4 + lag] == z[4])
        # Early writes left unchanged cannot disguise the first mismatch.
        for j in range(1, lag):
            assert e.obstruction(h, j) == 0
        expected = {
            e.B: -sp.Rational(417170194199, 304964880200),
            e.D: -sp.Rational(34856481, 166015625),
        }
        near = (t == 5) == (r == e.D)
        assert e.obstruction(h, lag) == expected[e.D if near else e.B]
        assert e.obstruction(h, 4) < -6
        # The equation vanishes exactly for a common complex filter and
        # different, preparation-dependent complex gains, for either colour.
        controls = []
        for i, z in enumerate(h):
            w = z.copy()
            for j, gain in enumerate([1 + 2j, 2 - 1j], 1):
                w[4:, 1, j] = gain * (i + 1) * w[4:, 1, 0]
                w[4 + lag :, 1, j] += (j + 1j) * w[4:-lag, 1, 0]
            controls.append(w)
        assert e.obstruction(controls, lag) == 0


def test_mirrored_visits_keep_all_samples():
    for r, k in product([e.B, e.D], [1, 2]):
        a, b = e.trace(5, r, k), e.trace(6, e.B + e.D - r, k)
        x, y = (3, 1) if r == e.D else (1, 3)
        np.testing.assert_array_equal(a[[4, 4 + x, 8]], b[[4, 4 + y, 8]])
