"""Independent checks in native owner order and observability controls."""

import json
from math import pi

import numpy as np

from . import clocks as c


def test_receipt():
    assert c.run() == json.loads((c.HERE / "result.json").read_text())


def test_actual_keys_and_both_linear_extensions():
    homes = c.fork.HOMES
    # Order words by native key, independently of the ABCDE calculation.
    for order in (c.EDGES, (*c.EDGES[:2], *reversed(c.EDGES[2:]))):
        edges = tuple((homes[i], homes[j]) for i, j in order)
        for letter in "CBD":
            start = c.NAMES.index(letter)
            f = c.law.Sector(
                edges,
                {homes[k]: (4 if k == start else 5 if k == 4 else 0) for k in range(5)},
                [0] * 4,
            )
            mass = np.zeros((2, 2))
            for w, p in f.distribution(3).items():
                neutral, pilot = (
                    homes.index(f.owners[w.index(label)]) for label in (4, 5)
                )
                if pilot not in ((0, 2) if letter == "D" else (1, 3)):
                    continue
                if neutral not in ((1, 3) if letter == "D" else (0, 2)):
                    continue
                mass[
                    int(neutral != (0 if letter == "B" else start)),
                    int(pilot in (2, 3)),
                ] += p
            r = c.joint(letter)
            assert abs(mass.sum() - r["acceptance"]) < 1e-12
            assert np.max(abs(mass / mass.sum() - r["joint"])) < 1e-12


def test_minimality_controls():
    # One label admits aliases at all whole visit counts.
    for label in (4, 5):
        t = 1 + pi / c.rate(label)
        for n in (1, 2, 3, 4, 5):
            assert abs(c.model(label, n, t) - c.model(label, n)) < 1e-13
        assert abs(c.model(9 - label, 1, t) - c.model(9 - label, 1)) > 0.004
    # A tilted stationary gain and exposure cannot be resolved by one neutral rate.
    assert abs(c.model(4, 1, 2) * 0.5 - c.model(4, 1)) < 1e-14
    assert c.model(4, 2, 2) * 0.5 < 1e-15
    assert abs(1 - c.model(4, 2)) < 1e-14


def test_matching_source():
    weight = np.zeros(4)
    for (word, flux, tape), a in c.law.primary(
        (0, 0, 0, 0, 6), c.EDGES, [0] * 4
    ).items():
        if flux[0]:
            continue
        assert word[4] == 5 and tape[0][2:4] == (2, 0) and not any(flux)
        f, gate = c.tree(word.index(4))
        assert f.initial == word
        for w, p in zip(f.words, abs(gate[2] @ f.launch()) ** 2, strict=True):
            if p > 1e-14:
                k = w.index(4)
                assert k % 2 == word.index(4) % 2 and abs(p - 0.5) < 1e-13
                weight[k] += abs(a) ** 2 * p
    assert np.max(abs(weight - 0.125)) < 1e-13


def test_two_unequal_visits():
    # The neutral average and coherent double rates allow these unequal visits.
    for label in (4, 5):
        trial = sum(c.model(label, 1, t) for t in (0, 2)) / 2
        if label == 4:
            assert abs(trial - c.model(label, 1)) < 1e-14
        else:
            assert abs(trial - c.model(label, 1)) > 0.001
    # The nonnegative diagnostic for arbitrary (including correlated) exposures.
    w = c.rate(5)
    x = np.array([[0, 2], [1, 1], [2, 0], [1.1, 0.85]]) * 2 * w
    u, v = x.T
    c0 = np.cos(2 * w)
    defect = (np.cos(u) + np.cos(v) - 2 * c0) ** 2 + (np.sin(u) - np.sin(v)) ** 2
    assert defect[1] < 1e-20 and min(defect[[0, 2, 3]]) > 1e-6
    assert np.allclose(
        defect,
        2 + 2 * np.cos(u + v) - 4 * c0 * (np.cos(u) + np.cos(v)) + 4 * c0**2,
        rtol=0,
        atol=1e-14,
    )


def test_observable_error_bound():
    w = c.rate(5)
    a = (c.G / w) ** 2
    g = np.cos(2 * w)
    rng = np.random.default_rng(204)
    t = rng.uniform(0, 2, (2, 500))
    L = rng.uniform(0.8, 1, 500)
    t[:, 0] = 1
    L[0] = 1
    M = (L * a * np.sin(w * t) ** 2).sum(axis=0)
    U = L * a * np.sin(w * t.sum(axis=0)) ** 2
    bound = 4 * (1 - g) ** 2 - 4 * U / a + 8 * g * M / a
    target = L * abs(
        np.exp(2j * w * t[0]) + np.exp(-2j * w * t[1]) - 2 * g
    ) ** 2 + 4 * (1 - g) ** 2 * (1 - L)
    assert np.max(abs(target - bound)) < 1e-14
    assert np.all(L * (t[0] - t[1]) ** 2 * (g * np.sin(2 * w)) ** 2 <= bound + 1e-14)
