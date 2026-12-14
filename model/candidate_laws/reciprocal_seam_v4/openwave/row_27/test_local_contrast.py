"""Exact marker transfer coefficients and a matched preparation outside the family."""

from itertools import combinations
import json

import numpy as np

from . import local_contrast as m, local_wave
from ..row_26 import one_visit, six_radii as s

DATA = json.loads(m.OUT.read_bytes())


def test_replay_and_nulls():
    assert m.read() == DATA
    assert DATA["chart"] == s.chart()
    assert 1 / 729 - m.T / 6 > 0
    np.testing.assert_array_equal(
        np.array(DATA["trials"]["middle"]["hits"])[:, :3],
        np.array(DATA["trials"]["inner"]["hits"])[:, :3],
    )
    direct = json.loads(local_wave.OUT.read_bytes())["direct_288_count_two"]
    for name, row in DATA["trials"].items():
        hits = np.array(row["hits"]) / m.UNIT
        assert hits.min() >= 0 and hits.sum(-1).max() <= 1
        np.testing.assert_array_equal(hits[0, 0, 0], hits[1, 0, 0])
        np.testing.assert_array_equal(hits[0, :3, 1], hits[1, :3, 1])
        if name in direct:
            np.testing.assert_allclose(hits[:, 1, 0], direct[name], atol=2e-14, rtol=0)
            assert row["predicted"] == row["at_480"]
    baseline = np.array(DATA["trials"]["dephased"]["contrast"]) / m.UNIT
    np.testing.assert_array_equal(
        baseline[:, :, 0], [[0, 0], [0.25, 0], [0.25, 0], [9 / 16, 1 / 16]]
    )
    assert not baseline[:, :, 1].any()


def propagate(z):
    # Unnormalized + launch. Every input column has a fixed number of
    # markers outside the reset site. Total count conservation reverses
    # the local coherence for the minus launch. The missing factor 1/2
    # in the density cancels the 2 in X+iY.
    out = []
    for layer in [(1, 3), (0, 2, 4)] * 2:
        for j in layer:
            z = (z + 1j * z[s.SWAP[j]]) / (1 + 1j)
        probes = []
        for site in [0, 5]:
            rows = s.ROWS[site]
            probes.append(z[rows[0]].conj().T @ z[rows[1]])
        out.append(probes)
    return np.array(out)


def test_exact_marker_coefficients():
    # All dyadic. Embed the five surviving one-marker columns after reset.
    keep = [0, 1, 3, 4, 5]
    words = 3 ** (5 - np.array(keep))
    z = np.zeros((729, 5), complex)
    z[words, range(5)] = z[words + 27, range(5)] = 1
    g = propagate(z)
    values = []
    for k in [1, 2, 3]:
        r = np.zeros((5, 5))
        for i, j in combinations(range(5), 2):
            gap = abs(s.RING.index(keep[i]) - s.RING.index(keep[j]))
            if min(gap, 6 - gap) == k:
                r[i, j] = r[j, i] = -1
        response = (g * r).sum(axis=(-2, -1))
        assert not response[0, 0] and not response[:3, 1].any()
        assert response[1, 0].imag == 0 and response[1, 0] == response[2, 0]
        values.append([response[1, 0], *response[3]])
    np.testing.assert_array_equal(
        16 * np.array(values),
        [[8, 1 - 9j, 3 - 4j], [0, -6 + 2j, 3 - 3j], [0, -3 + 3j, -1j]],
    )
    for name, rho in s.launches():
        source = np.einsum("ijk,kj->i", s.P[:3], rho - s.EYE / 6)
        x, y, w = source @ np.asarray(values)
        expected = m.pack(m.T * np.array([x.real, y.real, y.imag, w.real, w.imag]))
        row = DATA["trials"][name]
        assert expected == row["at_288"] + row["at_480"]


def test_matched_pair_control():
    # D and E both have total squared norm 36 before reset.
    z = np.zeros((729, 25), complex)
    z[:, 0] = one_visit.three()
    z[0, 1:] = 1
    x = np.zeros((729, 18), complex)
    for j in range(3):
        x[[3**j, 3 ** (5 - j)], 6 * j : 6 * j + 6] = 1
    gains = []
    for v in (z, x):
        assert np.vdot(v, v) == 36
        for j, rows in enumerate(s.ROWS):
            marginal = v[rows].reshape(3, -1)
            np.testing.assert_array_equal(
                marginal @ marginal.conj().T, np.diag([30, 6, 0])
            )
            if j < 5:
                diff = v - v[s.SWAP[j]]
                assert np.vdot(diff, diff) == (0 if j == 2 else 24)
        # Keep the old value at 2 as a separate column index.
        old = v[s.ROWS[2]].transpose(1, 0, 2).reshape(243, -1)
        u = np.zeros((729, old.shape[1]), complex)
        u[s.ROWS[2][:2]] = old
        u = u[:, u.any(axis=0)]
        gains.append(np.trace(propagate(u), axis1=-2, axis2=-1))
    diff = gains[0] - gains[1]
    np.testing.assert_array_equal(192 * diff[3], 36 * np.array([2 + 14j, -12 + 14j]))
    assert 192 * diff[1, 0] == -192
    row = DATA["trials"]["diluted_three"]
    residual = np.array(row["at_480"]) - row["predicted"]
    np.testing.assert_array_equal(9 * 24576 * residual, m.UNIT * np.array([-18, 70]))


def test_error_margins():
    eps = 1e-6
    a, b = 4 * eps * np.array([1 + 3 / 8 + 3 / 4 + 3 / 4, 1 + 7 / 24 + 7 / 12 + 1 / 4])
    assert max(a, b) < 1 / 24576
    assert a < 2 / 24576 and b < 70 / (9 * 24576)
