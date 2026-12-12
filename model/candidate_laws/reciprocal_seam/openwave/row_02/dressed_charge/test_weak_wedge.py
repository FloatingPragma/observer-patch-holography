"""Cross-check the measured transfer with exterior powers of independent site matrices."""

from itertools import combinations
from math import sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_wedge as w


def minor(u, n):
    sites = list(combinations(range(4), n))
    return np.array([[np.linalg.det(u[np.ix_(a, b)]) for b in sites] for a in sites])


def embedding(n):
    keys = list(combinations(range(4), n))
    words = w.register(n)
    out = np.zeros((len(words), len(keys)), dtype=int)
    for i, word in enumerate(words):
        if 0 in word:
            continue  # Pick one set of surviving blank labels.
        pos = w.charges(word)
        complement = [j for j in range(4) if j not in pos]
        out[i, keys.index(pos)] = w.m.sign([word[j] for j in complement])*w.m.sign([*pos, *complement])
    return out


def test_signed_embedding_and_exact_electric_costs():
    for n in (1, 2):
        v = embedding(n)
        assert np.all(v.T@v == (6 if n == 1 else 2)*np.eye(v.shape[1]))
        for i, j in combinations(range(4), 2):
            u = np.eye(4)
            u[[i, j]] = u[[j, i]]
            assert np.array_equal(v[w.swap(n, i, j)], -v@minor(u, n))
        for word, value in zip(w.register(n), w.field(n), strict=True):
            a, b, h, z = [int(x == 4) for x in word]
            assert value == 6.75+.75*(z-b-h)
    assert not np.array_equal(w.field(1, False), w.field(1))


def test_all_complex_transition_amplitudes():
    # Build the ordered one-body operation from a diagonal and three rank-one terms.
    v = embedding(2)/sqrt(2)
    u = np.diag(np.exp(-1j*w.STEP*np.array([0, -.75, -.75, .75])))
    full = np.diag(np.exp(-1j*w.STEP*w.field(2)))
    for i in w.EDGES:
        a = np.eye(4)[0]-np.eye(4)[i]
        u = expm(.5j*w.STEP*np.outer(a, a))@u
        full = w.pulse(2, full, i)
    factor = np.exp(-1j*(6.75+3)*w.STEP)
    np.testing.assert_allclose(full@v, factor*v@minor(u, 2), atol=1e-14)
    for k in w.SNAPSHOTS:
        step = np.linalg.matrix_power(u, k)
        for i, a in enumerate(("B", "H"), 1):
            np.testing.assert_allclose(w.evolution(1, k, arm=a)[1], abs(step[:, i])**2, atol=1e-13)
        values = abs(minor(step, 2)[:, w.PAIRS.index((1, 2))])**2
        np.testing.assert_allclose(w.evolution(2, k)[1], values, atol=1e-13)
        assert np.max(abs(w.evolution(2, k, odd=False)[1]-values)) > .1


def test_copying_placement_after_each_phase():
    v = w.insert(2, True)
    rho = np.outer(v, v.conj())/np.vdot(v, v)
    words = w.register(2)
    mask = np.array([[w.charges(a) == w.charges(b) for b in words] for a in words])
    for _ in range(4):
        for i in w.EDGES:
            phase = w.pulse(2, np.eye(len(v)), i)
            rho = (phase@rho@phase.conj().T)*mask
    diag = np.sqrt(np.maximum(rho.diagonal().real, 0.))
    np.testing.assert_allclose(w.counts(2, diag), w.dephased(4), atol=1e-13)


def test_one_charge_predicts_two_and_tests_angular_input():
    data = w.run()
    for n in (1, 2):
        for odd in (False, True):
            v = w.insert(n, odd)
            assert np.isclose(np.vdot(v, v), w.m.launch(n, odd=odd), atol=1e-20, rtol=1e-13)
    for k, row in data["paths"].items():
        low, high = np.array(row["predicted"]).T
        assert np.all(high-low < .00008)
        values = w.evolution(2, k)[1]
        assert np.all((low < values) & (values < high))
        for label, obs in row["pair"].items():
            f, e = w.rates(obs)
            assert bool(np.all((low <= f+e) & (high >= f-e))) == (label == "odd")
    first = data["paths"][4]
    for key, label in (("even", "even"), ("unmatched", "odd")):
        rate, err = w.rates(first["pair"][label])
        assert first[key]["predicted"][2][1] < rate[2]-err or first[key]["predicted"][2][0] > rate[2]+err
    for name, prob in dict(parallel=1, orthogonal=0, oblique=.2, fast=1).items():
        row = data["spin"][name]
        assert sum(row) == w.m.SHOTS
        a, b = row[-2:]
        assert a+b > 1500 and abs(a/(a+b)-prob) < .05
    first["single"]["real"]["failures"] += 1
    with pytest.raises(ValueError, match="Incomplete bank"):
        w.forecast(first["single"])
