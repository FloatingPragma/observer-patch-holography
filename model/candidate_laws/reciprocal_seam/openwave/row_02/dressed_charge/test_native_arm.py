"""Independent current, aperture, coherence and endpoint checks from zero flux."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import native_arm as arm


@pytest.mark.parametrize("ends,vacancies,n,cost", (
    (False, False, 303, 35816), (False, True, 311, 35870),
    (True, False, 77, 5314), (True, True, 80, 5341),
))
def test_issued_comparisons(ends, vacancies, n, cost):
    report = arm.report(ends, vacancies)
    edges = report["active"]
    path = report["path"]
    initial = report["initial"]
    a, b = path[:2]
    w = arm.fixed.archive()
    active = {tuple(sorted(e)) for e in edges}
    assert len(active) == len(initial)-1
    enrolled = {tuple(sorted((i, int(j)))) for i in initial for j in w["peers"][i, w["enrolled"][i]]}
    assert enrolled-active == set(report["closed_exits"]+report["closed_chords"])
    assert active <= enrolled
    assert [e for e in edges if {initial[i] for i in e} == {0, 6}] == [(a, b)]
    terms = repair_terms(initial[a], initial[b])
    assert len(terms) == 4 and all(t.amplitude**2 == F(1, 4) for t in terms)
    pair = arm.launches(ends, vacancies)
    assert [len(z.steps) for z in pair] == [n, n]
    for k, z in enumerate(pair):
        word = initial.copy()
        meter = ElectricField(edges)
        assert not any(meter.read(*e) for e in edges)
        for index, (entry, expected) in enumerate(z.steps):
            if entry is not None:
                i, j, prior, after = entry
                assert meter.read(i, j) == prior
                if index:
                    t = swap_term(word[i], word[j], prior)
                else:
                    t = next(x for x in terms if int(x.right == arm.L) == k)
                meter.apply_term(i, j, t)
                word[i], word[j] = t.left, t.right
                assert meter.read(j, i) == -after
            meter.step()
            assert meter.divergence() == {i: CHARGE_THIRDS[word[i]]-CHARGE_THIRDS[initial[i]]
                                          for i in initial}
            assert sum(int(meter.read(*e))**2 for e in edges) == expected
        assert z.labels == word
        assert z.flux == {e: meter.read(*e) for e in edges}
        assert sum(c for _, c in z.steps) == cost-12*k
        assert meter.enclosed(path) == 0
        assert [word[i] for i in path] == [arm.L if i == k else (0 if vacancies else arm.U)
                                           for i in range(len(path))]
        if vacancies:
            assert word[13 if ends else 2682] == word[5 if ends else 2685] == arm.U
        assert report["sharp_targets"][k] == tuple(
            (j, k != j, z.flux[a, b], z.steps[-1][-1]) for j in range(2))
    x, y = arm.load(ends, vacancies)
    assert abs(x)**2 == pytest.approx(.5)
    assert y/x == pytest.approx(-np.exp(1j/9))
    assert report["p_minus"] == pytest.approx((1+np.cos(1/9))/2)
    control = arm.launches(ends, vacancies, False)
    assert all(len(z.steps) == n for z in control)
    assert report["control"] == tuple(9*abs(k-int(not ends)) for k in range(len(path)))


@pytest.mark.parametrize("ends", (False, True))
def test_relative_spectrum_and_load_control(ends):
    before = arm.fixed.terminated() if ends else arm.fixed.source()
    old = np.array(arm.fixed.verify(*before)[2])
    n = len(old)
    diff = np.diff(np.eye(n), axis=0)
    for vacancies in (False, True):
        panel = arm.report(ends, vacancies)
        current = np.array(panel["squares"])
        np.testing.assert_array_equal(current-old, np.full(n, -3 if ends else -156))
        labels = np.eye(n, dtype=int) if vacancies else np.ones((n, n), int)
        extra = 8*np.sum(np.diff(labels, axis=1)**2, axis=1)
        np.testing.assert_array_equal(extra, panel["contrast"])
        for j in (1, .5):
            kinetic = j*diff.T@diff/2
            h = kinetic+np.diag(current/36+extra)
            original = kinetic+np.diag(old/36+extra)
            np.testing.assert_allclose(np.linalg.eigvalsh(h)-np.linalg.eigvalsh(original),
                                       float(F(panel["offset"])), atol=1e-12, rtol=0)
            if j == 1:
                modes, v = np.linalg.eigh(h)
                released = v@(np.exp(-1j*modes)*v[0])
                assert panel["p_inside_with_contrast"] == pytest.approx(
                    np.linalg.norm(released[1:-1])**2, abs=1e-12)
                assert panel["p_inside_without_contrast"] > .097
            if not vacancies:
                if j == 1:
                    bare = h-(1+(current[1]+current[2])/72)*np.eye(n)
                    assert np.linalg.norm(bare, 2) <= 25/24+1e-12
                    assert np.linalg.norm(expm(-1j*h)[1:-1, 0])**2 >= (.5-(25/24)**3/6)**2
                continue
            levels, basis = np.linalg.eigh(h)
            assert levels[2]-levels[1] >= 77/12
            low = basis[:, :2]@basis[:, :2].T
            assert np.linalg.norm(low[1:-1], 2) <= 6/83
            assert np.linalg.norm((np.eye(n)-low)[:, [0, -1]], 2) <= 6/83
            for t in (1, 3, 10):
                assert np.linalg.norm(expm(-1j*h*t)[1:-1, [0, -1]], 2)**2 <= (12/83)**2
