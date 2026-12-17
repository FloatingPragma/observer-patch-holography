"""The ordinary inverse uses only repeated launches and classical detections."""

import numpy as np
import pytest

from . import journal_return as jr
from . import journal_score as score
from .test_motion import same, saved
from .test_patch_transfer import analytic, first


def test_blind_and_unmonitored():
    same(jr.make(), saved("journal_return"))
    same(score.make(), saved("journal_score"))
    record = score.make()
    assert record["readings"] == 324
    assert record["worst"] < 4.8e-7
    assert record["failure"] < 2e-22
    assert record["coherent_difference"] < 1.3e-8
    assert record["mean_registration"] < 9.4e-8 and record["mean_check"] < 5.9e-7
    data = saved("patch_arrivals")
    first_only = {t: data["teams"][t]["first"] for t in jr.ENDS}
    out = jr.infer(first_only, saved("patch_journals"))
    f = np.array(out["free_real"]) + 1j * np.array(out["free_imag"])
    assert score.compare_phase(f, analytic()[-1]) < 1e-8
    assert out["difference"] < 6.5e-9
    assert out["least"] > 0.0038


def test_independent_row_phases():
    f = analytic()[-1]
    c = []
    w = []
    rng = np.random.default_rng(92)
    for team in jr.ENDS:
        _, y = first(f, team)
        y = (np.exp(2j * np.pi * rng.random(9)))[:, None] * y
        p = np.eye(9)[[jr.M.index(t) for t in team]]
        c.extend(y)
        w.extend(np.vstack([p, y[:6] @ (np.eye(9) - p.T @ p)]))
    out, tree, err = jr.align(np.stack(c), np.stack(w))
    assert len(tree) == 17 and max(e[-1] for e in tree) == 4
    assert err < 1e-12
    assert score.compare_phase(out, f) < 1e-12
    with pytest.raises(ValueError, match="Incomplete"):
        jr.align(np.vstack([np.eye(9)] * 2), np.vstack([np.eye(9)] * 2))


def test_minimum_and_one_patch_ambiguity():
    f = analytic()[-1]
    g = f.copy()
    g[[jr.M.index(t) for t in jr.ENDS[0]]] *= 1j
    _, one = first(f, jr.ENDS[0])
    _, alt = first(g, jr.ENDS[0])
    assert np.linalg.norm(alt - 1j * one) < 1e-12
    assert score.compare_phase(g, f) > 1
    basis = np.stack(list(jr.gram()))
    assert np.max(abs(np.einsum("kij,lji->kl", basis, basis) - np.eye(80))) < 1e-12
    cols = np.vstack([first(f, t)[1] for t in jr.ENDS])
    e = np.einsum("ij,ik->ijk", cols.conj(), cols)
    codes = saved("patch_journals")["phase_words"]
    effects = jr.tests(e, codes)
    mat = np.einsum("kij,lji->kl", effects, basis).real
    # Exhibit two positive mixtures indistinguishable on the first
    # four words but separated by a fifth ordinary arrival reading.
    v = np.linalg.svd(mat[:72])[-1][-1]
    variation = np.einsum("i,ijk->jk", v, basis)
    assert np.linalg.eigvalsh(np.eye(9) / 9 + 0.1 * variation).min() > 0
    assert np.linalg.eigvalsh(np.eye(9) / 9 - 0.1 * variation).min() > 0
    assert abs(mat[:72] @ v).max() < 1e-12
    assert np.linalg.norm(mat[72:] @ v) > 0.0038
    assert np.linalg.svd(mat, compute_uv=False)[-1] > 0.0038
