"""All missed marginals, exact degeneracy and propagation on occupied guides."""

import json
from itertools import combinations
from math import comb
from fractions import Fraction as F

import numpy as np

from . import fourth_signal as m
from .history_check import compare
from . import six_radii as s

DATA = json.loads(m.OUT.read_bytes())


def test_mask_and_match():
    compare(m.read(), DATA, ("hit", "contrast", "three", "four", "excess_at_four"))
    x = m.shared()
    assert abs(x).max() == 15 and x.sum() == 0
    for j in range(5):
        assert np.array_equal(x, x[s.SWAP[j]])
    for sites in combinations(range(6), 3):
        assert not x.reshape((3,) * 6).sum(axis=sites).any()
    # The two swaps probe the fourth moment independently of propagation.
    y = np.arange(729)
    swap = x[s.SWAP[0] == y].sum()
    pair = x[s.SWAP[0][s.SWAP[2]] == y].sum()
    assert swap == 0 and F(9 * int(pair), 8 * 15 * 729) == F(1, 270)
    assert F(1, 128) < F(6, 729)
    fourth = F(945, 1024 * 270 * 16)
    assert fourth == F(7, 128 * 256)
    assert F(2, 3) * (F(5, 2) * fourth - F(3, 128 * 1024)) == F(67, 196608)
    core, shared = (DATA["trials"][k] for k in ["core", "shared"])
    assert shared["hit"][:3] == core["hit"][:3]
    assert shared["four"] == [0] * 3
    assert abs(core["four"][2] / m.UNIT - 1 / 768) < 1e-11


def test_all_classical_exchangeable_laws():
    # Enumerate every inventory extremum. Include the odd third-colour case.
    digits = np.indices((3,) * 6).reshape(6, 729)
    labels = 7 * (digits == 0).sum(0) + (digits == 1).sum(0)
    for d in range(2, 6):
        vals = np.ones((729, 3, 3), complex)
        # Diagonal spectators selected one word at a time, via their
        # first d digits. Each transmitted off-diagonal acquires a phase.
        for j in range(d):
            h = digits[j, None, :] == np.arange(3)[:, None]
            vals *= 1 + 1j * (h.T[:, None, :].astype(int) - h.T[:, :, None].astype(int))
        per = (np.sum(vals, axis=(1, 2)).real - 1) / (8 * 2**d)
        for lab in np.unique(labels):
            take = labels == lab
            same = digits[0] == digits[1]
            both = same & (digits[2] == digits[3])
            p = 0.5 * (1 - same[take].mean())
            u = (3 * same[take].mean() - 1) / 4
            v = (9 * both[take].mean() - 6 * same[take].mean() + 1) / 8
            assert (
                abs(
                    per[take].mean() - (1 - d * (d - 1) * u / 2 + comb(d, 4) * v) / 2**d
                )
                < 1e-12
            )
            assert abs(u + 1.5 * (p - 1 / 3)) < 1e-14


def test_unseen_setting_and_reconstruction():
    for label, expect in [
        ("blank", 0),
        ("core", 1 / 768),
        ("shared", 0),
        ("half", 1 / 1536),
    ]:
        now = np.array(DATA["trials"][label]["hit"])
        zero = np.array(DATA["trials"]["blank"]["hit"])
        delta = 1.5 * (now - zero) / m.UNIT
        assert abs(delta @ [264, -1664, 3840, -1536] / 603 - expect) < 1e-10


def test_uninterrupted_return_with_all_gates():
    # Keep the simultaneous gates that were removed using exchangeability.
    weights = (1 + m.AMP * m.shared() / 15) / 729
    for d in range(2, 6):
        n = 243
        paths = np.eye(729, dtype=complex)[np.argsort(s.ROWS[d].ravel())]
        for k in range(d):
            for j in range((d - 1 + k) % 2, 5, 2):
                paths = (paths + 1j * paths[s.SWAP[j]]) / (1 + 1j)
        t = np.einsum("jxjy->xy", paths.reshape(3, n, 3, n))
        effect = (np.sum(abs(t) ** 2, 0) - 1) / 8
        got = effect @ weights[s.ROWS[d]].sum(0)
        assert abs(got - DATA["trials"]["shared"]["contrast"][d - 2] / m.UNIT) < 1e-11


def test_held_product_input():
    p = np.array([0.75, 0.2, 0.05])
    weights = p
    c = []
    for d in range(2, 6):
        weights = np.kron(weights, p)
        c.append(m.diagonal(np.diag(weights), d) - 2.0 ** (-d))
    change = (1 - p @ p) / 2 - 1 / 3
    assert abs(m.separate(np.array(c))[0][-1] - change) > 0.005
    assert np.max(abs(m.separate(np.array(c))[-1] - change)) < 1e-13
