"""Audit all nine-site support words, their charged switches and target filters."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    alternating_source as source, interacting_arm as arm,
)


def test_all_registered_words_have_the_native_generator():
    path, branches = source.terminated()
    edges = source.links(path, branches)
    for s in arm.SETTINGS:
        labels = source.preparation(path, branches)
        for i in s:
            labels[branches[i][0]] = source.U
        codes, h = arm.generator(s, 1)
        direct = np.zeros_like(h)
        for row, w in enumerate(codes):
            for i, site in enumerate(path):
                labels[site] = source.L if (w >> i) & 1 else source.U
            f = source.field(edges, labels)
            direct[row, row] = sum(a*a for a in f.values())
            for j, (a, b) in enumerate(edges[:8]):
                op = swap_term(labels[a], labels[b], f[a, b])
                if op.left != op.right:
                    moved = w ^ (3 << j)
                    direct[row, codes.index(moved)] = -18
                    direct[row, row] += 18
                    changed = dict(labels)
                    changed[a], changed[b] = op.left, op.right
                    assert source.field(edges, changed) == {**f, (a, b): op.flux}
        np.testing.assert_array_equal(direct, h)


@pytest.mark.parametrize("gain", (1, .5))
def test_directional_threshold_search(gain):
    low, nearest = arm.scan(gain)
    assert len(arm.SETTINGS) == 32
    assert min(low)[1] == (0, 8)
    for k, (bottom, s) in enumerate(low):
        mirror = tuple(8-i for i in reversed(s))
        tied = {t for t in arm.SETTINGS if len(t) == k and abs(arm.lines(t, gain).ground-bottom) < 1e-8}
        assert tied == {s, mirror}
    second = np.diff([b for b, _ in low], 2)
    assert second[1] > .039 and 0 < second[2] < .016 and second[3] < 0
    assert nearest[0] > F(55, 100000)
    assert nearest[3] == (0 if gain == 1 else 1)
    assert arm.pass_bound() < F(3, 100000)


@pytest.mark.parametrize("gain", (1, .5))
def test_insertion_projection_and_frequency_filter(gain):
    for s, i in [((0, 8), 4), ((0, 4, 8), 2)]:
        t = arm.toggle(s, i)
        words, h = arm.generator(s, gain)
        dest, after = arm.generator(t, gain)
        e, x = eigh(h/36, driver="evd")
        f, y = eigh(after/36, driver="evd")
        amplitudes = np.zeros((len(dest), 3))
        for row, w in enumerate(words):
            for j in arm.PORTS:
                if w & (1 << j):
                    continue
                sign = (1, -1, 1, -1, 1)[j//2]
                rank = sum((w >> k) & 1 for k in range(j))
                amplitudes[dest.index(w+2**j)] += x[row, 0]*np.array(
                    [int(i == j), sign/5, (-1)**rank*sign/5])
        weights = (y.T @ amplitudes)**2
        for j, reader in enumerate(("local", "orbital", "parity")):
            p, q = arm.insertion(s, i, gain, reader)
            assert abs(float(p)-weights[:, j].sum()) < 1e-10
            assert abs(float(p*q)-weights[0, j]) < 1e-10
        if i == 4:
            assert weights[0, 2] < 1e-25
        else:
            assert weights[0, 2] > .04
        phase = (f-e[0]-1/24)/6
        filt = np.sin(2**21*phase)/(2**21*np.sin(phase))
        assert np.all(filt**2 @ weights < float(arm.pass_bound()))
        if i == 2:
            assert weights[0, 0] > .4 and weights[0, 1] < .002


def test_reject_incomplete_or_displaced_basis():
    _, h = arm.generator((0, 4, 8), 1)
    values, basis = np.linalg.eigh(h/36)
    with pytest.raises(ValueError, match="line residual"):
        arm.certify(h, values+.0001, basis)
    basis[:, -1] = basis[:, 0]
    with pytest.raises(ValueError, match="line residual"):
        arm.certify(h, values, basis)
