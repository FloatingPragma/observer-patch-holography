"""Independent frame and event checks for the two scans."""

import json
from itertools import combinations

import numpy as np
import pytest
from flint import arb, arb_mat

from . import common_effects as c
from .test_motion import same, saved


def test_replay():
    d = c.report()
    same(json.loads(json.dumps(d)), saved("common_effects"))
    assert d["own_support_only"]["any_event_difference"] < 0.014461
    assert d["both_support_tests"]["any_event_difference"] < 0.0003211
    assert d["calibrated_support"]["any_event_difference"] < 1.945e-5
    assert d["sampling_failure"] < 9.58e-8
    assert d["held_history"]["nonempty"] == 3204
    assert max(d["held_history"]["tv_to_counts"]) < 1.072e-6
    assert all(row["dephased_max_miss"] > 0.21 for row in d["panels"])


def matrix(v):
    m = np.diag(v[:6]).astype(complex)
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        m[i, j] = (v[6 + 2 * k] + 1j * v[7 + 2 * k]) / np.sqrt(2)
        m[j, i] = m[i, j].conjugate()
    return m


def test_independent_native_cycle_and_adaptive_event():
    from scipy.linalg import expm

    source, _, local = c.d.panels()
    sector, words, _, _, _ = c.d.born.release(source)
    U = np.eye(20)
    for layer in sector.layers:
        U = expm(-1j * sector._generator(layer)) @ U
    order = [(list(w).index(4), list(w).index(5)) for w in words]
    idx = [order.index(w) for w in c.d.ORD]
    U = U[np.ix_(idx, idx)]
    doc = saved("common_effects")
    estimates = []
    for site, panel, score in zip((0, 4), local["panels"], doc["panels"], strict=True):
        mask = np.array([site not in pair for pair in c.d.ORD])
        t = np.eye(20)[:, c.INDEX]
        fit = matrix(score["score"])
        estimates.append(fit)
        scan, _, _ = c.d.tag(panel["records"], 74)
        assert abs(np.trace(fit) - 1) < 1e-12
        for y in scan:
            p = np.trace(t[mask] @ fit @ t[mask].conj().T)
            assert abs(p - y) < 8e-8
            t = U @ t
    # An adaptive comparison. Keep the A colour outcome, wait one
    # or two cycles accordingly and ask E. Check the whole distribution.
    masks = [np.diag([j not in w for w in c.d.ORD]).astype(float) for j in (0, 4)]
    effects = []
    for k, p in enumerate((masks[0], np.eye(20) - masks[0])):
        for q in (masks[1], np.eye(20) - masks[1]):
            b = (q @ np.linalg.matrix_power(U, k + 1) @ p @ U)[:, c.INDEX]
            effects.append(b.conj().T @ b)
    np.testing.assert_allclose(sum(effects), np.eye(6), atol=1e-12)
    delta = estimates[0] - estimates[1]
    tv = sum(abs(np.trace(delta @ op)) for op in effects) / 2
    assert tv < doc["event_fit_gap"]
    assert abs(tv - doc["adaptive"]["tv"]) < 1e-12
    calc = [[np.trace(m @ op).real for m in estimates] for op in effects]
    np.testing.assert_allclose(calc, doc["adaptive"]["yy_yn_ny_nn"], atol=1e-12, rtol=0)


def test_rank_is_required():
    with pytest.raises(ValueError, match="Frame bound"):
        c.pivots(arb_mat([[1, 1], [1, 1]]), arb(0))
