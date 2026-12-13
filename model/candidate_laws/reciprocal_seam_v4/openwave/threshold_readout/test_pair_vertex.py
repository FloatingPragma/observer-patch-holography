"""Verify the open path, cross phase analysis, held bins and altered interaction."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_vertex as p

DATA = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
BASE = DATA["registered"]
ALT = DATA["adjacent"]


def test_replay_and_geometry():
    p.verify(p.read(), DATA)
    s, ids, distance, _ = p.setup()
    assert DATA["unit"] == p.UNIT == 10**10
    # Every possible charged order. Compare all signed writes in physical path order.
    n = np.array(DATA["holders"])
    at = np.array([(p.m.GUIDE.index(i), p.m.GUIDE.index(j)) for i, j in s.edges])
    for w, row in zip(s.words, s.fluxes, strict=True):
        labels = [w[s.owners.index(j)] for j in n]
        f = 1 + np.cumsum(np.choose(labels, [0, 1, 1, 1, 0, -3]))
        assert np.array_equal(f[at[:, 0]], row)
        assert f[-1] == -1
    np.testing.assert_allclose(108 * s.electric, 11 + 3 * distance, atol=1e-12, rtol=0)
    # Direct evolution including all failed bins. Relative phases drop the common 13/108.
    first = s._generator(s.layers[0])
    u = expm(-1j * first)
    grid = ids[::2, 1::2].ravel()
    local = u[np.ix_(grid, grid)]
    np.testing.assert_allclose(local, np.diag(local.diagonal()), atol=1e-13, rtol=0)
    g, tau = p.estimate(BASE["local"])
    np.testing.assert_allclose(
        local.diagonal() * np.exp(11j / 108),
        p.forecast(g, tau).ravel(),
        atol=1e-9,
        rtol=0,
    )
    np.testing.assert_allclose(
        -np.angle(local.diagonal() / local[0, 0]),
        p.angles(BASE["signs"]).ravel(),
        atol=3e-10,
        rtol=0,
    )


def test_three_transfers_and_shifted_sampling():
    assert BASE["local"] == ALT["local"]
    g, tau = p.estimate(BASE["local"])
    assert abs(g - np.pi / 4) < 1e-9 and abs(tau - 1 / 36) < 1e-9
    measured = p.angles(BASE["signs"])
    change = p.angles(ALT["signs"])
    assert max(np.max(abs(measured)), np.max(abs(change))) < 1.81
    assert np.max(abs(measured - measured.T)) > 0.04
    i, j = np.indices((6, 6))
    T = p.forecast(g, tau)
    for name, cells in DATA["cells"].items():
        n = len(cells)
        ix = np.ix_(cells, cells)
        wave = p.modes(n)
        actual = p.scores(measured, cells)
        # Add arbitrary separable phases after unwrapping.
        np.testing.assert_allclose(
            p.scores(measured + i * i - j * 7, cells), actual, atol=1e-13, rtol=0
        )
        kernel = p.kernels(n)
        np.testing.assert_allclose(
            p.scores(abs(2 * (i - j) - 1), cells), -kernel, atol=1e-13, rtol=0
        )
        contact = g * sum(c % 2 for c in cells) / n**2
        inferred = -(actual + contact) / kernel
        np.testing.assert_allclose(inferred, tau, atol=2e-9, rtol=0)
        pred = abs(np.sum(wave.conj() * T[ix], axis=(1, 2)) / n) ** 2
        obs = np.asarray(BASE["transfer_and_miss"][name]) / p.UNIT
        alt = np.asarray(ALT["transfer_and_miss"][name]) / p.UNIT
        assert np.sum(obs) < 1
        np.testing.assert_allclose(pred, obs[:-1], atol=1e-9, rtol=0)
        assert min(abs(alt[:-1] - pred)) > 0.00042
        shifted = -(p.scores(change, cells) + contact) / kernel
        assert np.min(abs(shifted - tau)) > 0.005
        if n == 6:
            np.testing.assert_allclose(
                shifted, [0.00672676, -0.00380796, 0.02249199], atol=1e-8, rtol=0
            )
    diff = p.scores(measured, DATA["cells"]["live"]) - p.scores(
        measured, DATA["cells"]["idle"]
    )
    assert abs(diff[0] + g / 3) < 3e-10


def test_error_budget():
    eps = 1e-6
    swap, transfer, odd = np.asarray(BASE["local"]) / p.UNIT
    assert 1 / (2 * np.sqrt((swap - eps) * (1 - swap - eps))) < 1.1
    assert transfer - eps > 0.499 and abs(2 * odd - 1) + 2 * eps < 0.018
    assert (1.1 * 0.018 + 2 * 0.786 + 0.028) / 0.499 < 3.3
    assert np.arcsin(2 * np.sqrt(2) * eps / 0.49) < 5.8 * eps
    assert 6 * (5.8 + 1.1 / 3) < 37.1
    assert 6 * 1.1 + 11 * 3.3 + 1 < 44


def test_vacancy_condition_on_alternative():
    """A local extension undetectable on occupied flights or a single mobile mark."""

    def adjacent_with_vacancy(w):
        n = len(w)
        return sum(
            {w[i], w[i + 1]} in ({1, 5}, {2, 5}, {3, 5})
            and ((i > 0 and w[i - 1] == 0) or (i + 2 < n and w[i + 2] == 0))
            for i in range(n - 1)
        )

    s, _, distance, _ = p.setup()
    for word, d in zip(s.words, distance, strict=True):
        line = [word[s.owners.index(i)] for i in p.m.GUIDE]
        assert adjacent_with_vacancy(line) == int(d == 1)
    for n in (6, 12, 200):
        for i in range(n):
            assert not adjacent_with_vacancy([1] * i + [5] + [1] * (n - i - 1))
            assert not adjacent_with_vacancy([0] * i + [5] + [0] * (n - i - 1))
